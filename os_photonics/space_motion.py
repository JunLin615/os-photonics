"""Frame-held native geometry, causal emission slices and arrival-time heat."""
from copy import deepcopy
from heapq import heappop, heappush
import json
import sys

import numpy as np

from . import space_network as net
from .space_dynamic import _gates, _power
from .space_guide import _complex, _pairs, _real
from .space_paths import C


def _place(spec, offsets):
    # Each channel can use its own unfolded coordinates for the same zone.
    paths, poses = [], []
    for path in spec["paths"]:
        channel = path["channel"]
        project = deepcopy(channel["project"])
        placed = {}
        for group, key in (("components", "instance_id"), ("observations", "observation_id")):
            for item in project.get(group, []):
                name = item[key]
                if name in path.get("motion", {}):
                    if name in placed:
                        raise ValueError("ambiguous moving instance")
                    index = net._index(path["motion"][name], len(offsets))
                    pose = item["pose"]
                    xyz = _real(pose["position_mm"], (3,))+offsets[index]
                    placed[name] = pose["position_mm"] = xyz.tolist()
        if set(placed) != set(path.get("motion", {})):
            raise ValueError("unknown moving instance")
        paths.append(dict(path, channel=dict(channel, project=project)))
        poses.append(placed)
    return dict(spec, paths=paths), poses


def _receive(carrier, source, active):
    incident = dict(zip(carrier.sources, source))
    gap = arrived = 0.
    for (_, names, _, _), packets in zip(carrier.paths, active):
        field = np.zeros(len(names), complex)
        gram = np.zeros((len(names), len(names)), complex)
        allocated = 0.
        for y, power, metric in packets.values():
            field += y
            allocated += power
            gram += metric
        # Mixed generations can have a different contraction than either
        # frozen operator. Do not certify an overtaking gain as passive.
        bound = float(np.linalg.eigvalsh(gram)[-1])
        if bound > (1+1e-10)**2:
            return dict(receive=names, packets=list(packets), squared_gain_bound=bound)
        incident.update(zip(names, field))
        arrived += allocated
        gap += allocated-_power(field)
    return incident, arrived, gap


def solve(*, carriers, frames, zones, links, windows, max_products, motion_mm_K):
    """Translate native projects at frame starts. Zero field before time zero."""
    if type(max_products) is not int or max_products < 1 or not carriers:
        raise ValueError("need carriers and positive max_products")
    thermal = net._Thermal(zones, links)
    shape = (len(motion_mm_K), 3)
    response = _real(motion_mm_K, shape+(len(zones),))
    times = _real([f["end_s"] for f in frames], (len(frames),))
    if not len(times) or times[0] <= 0 or np.any(np.diff(times) <= 0):
        raise ValueError("need increasing positive frame endpoints")
    active = [[{} for _ in c["paths"]] for c in carriers]
    history, geometry, flights, queue = [], [], [], []
    keys = ("source_J", "read_J", "dump_J", "unassigned_J", "bench_gap_J", "in_flight_J")
    totals = np.zeros(len(keys))
    time = 0.
    products = 0

    def report(status, **extra):
        budget = dict(zip(keys, totals), absorbed_J=thermal.absorbed.sum())
        budget["residual_J"] = totals[0]-totals[1:].sum()-budget["absorbed_J"]
        for flight in flights:
            a, b = flight["arrival_s"]
            flight["in_flight_J"] = flight["allocated_W"]*max(0., b-max(a, time))
        budget["flight_check_J"] = sum(x["in_flight_J"] for x in flights)-totals[-1]
        return dict(status=status, history=history, through_s=time, products=products,
                    geometry=geometry, flights=flights, budget=budget, thermal=thermal.report(),
                    temperature_K=thermal.T.tolist(), **extra)

    for frame_id, (frame, end) in enumerate(zip(frames, times)):
        if set(frame) != {"end_s", "source", "offset_mm"} or len(frame["source"]) != len(carriers):
            raise ValueError("need offsets and one drive per carrier")
        held = thermal.T.tolist()
        offsets = _real(frame["offset_mm"], shape)+response@(thermal.T-thermal.initial)
        loops, sources, paths = [], [], []
        for spec, drive in zip(carriers, frame["source"]):
            moved, poses = _place(spec, offsets)
            try:
                c = net._Carrier(moved, len(zones), max_products-products)
            except net._SetupLimit as limit:
                return report("unresolved_budget", products_lower_bound=products+limit.args[0])
            products += c.setup
            loops.append(c)
            sources.append(_complex(drive, (len(c.sources),)))
            paths.append([dict(position_mm=pose, branches=branches,
                               delays_s=[d for d, _, _, _ in line])
                          for pose, branches, (_, _, line, _) in zip(poses, c.branches, c.paths)])
        if len({c.wave for c in loops}) != len(loops):
            raise ValueError("need distinct carriers")
        geometry.append(dict(start_s=time, held_K=held, paths=paths))
        if not all(node.update(held) for c in loops for node in c.nodes):
            return report("uncovered_temperature")
        work = sum(len(c.delays)+len(c.nodes) for c in loops)
        while time < end:
            if products+work > max_products:
                return report("unresolved_budget")
            while queue and queue[0][0] == time:
                _, k, i, j, packet = heappop(queue)
                if packet is None:
                    del active[i][j][k]
                else:
                    active[i][j][k] = packet
            until = min(end, queue[0][0]) if queue else end
            fields, pending = [], []
            heat, powers = np.zeros(len(zones)), np.zeros(len(keys))
            products += work
            for i, (c, source) in enumerate(zip(loops, sources)):
                result = _receive(c, source, active[i])
                if isinstance(result, dict):
                    return report("unresolved_overlap", carrier=i, **result)
                incident, arrived, gap = result
                outgoing, losses, deficit = c.scatter(incident, heat)
                read = np.array([outgoing[p] for p in c.read])
                dump = np.array([outgoing[p] for p in c.dump])
                launches = []
                sent = 0.
                for j, (names, _, line, _) in enumerate(c.paths):
                    x = np.array([outgoing[p] for p in names])
                    launches.append(_pairs(x))
                    power = _power(x)
                    sent += power
                    if power:
                        for delay, A, w, tap in line:
                            if w:
                                until = min(until, time+delay)
                                pending.append((i, j, tap, delay, A@x, power*w, A@A.conj().T/w))
                powers += [_power(source), _power(read), _power(dump), deficit, gap, sent-arrived]
                fields.append(dict(read=_pairs(read), dump=_pairs(dump), launches=launches,
                                   absorbed_W=losses, arriving_W=arrived))
            if until <= time or any(until+d <= time+d for _, _, _, d, *_ in pending):
                return report("unresolved_clock")
            for i, j, tap, delay, y, watts, gram in pending:
                a, b = time+delay, until+delay
                k = len(flights)
                flights.append(dict(frame=frame_id, carrier=i, path=j, tap=tap,
                                    emission_s=[time, until], arrival_s=[a, b],
                                    allocated_W=watts, field=_pairs(y)))
                heappush(queue, (a, k, i, j, (y, watts, gram)))
                heappush(queue, (b, k, i, j, None))
            dt = until-time
            totals += dt*powers
            thermal.advance(heat, dt)
            history.append(dict(start_s=time, end_s=until, frame=frame_id, carriers=fields,
                                held_K=held, end_K=thermal.T.tolist(), heat_W=heat.tolist()))
            time = until
    frequencies = np.array([2*np.pi*C*1e6/c.wave for c in loops])
    return dict(report("solved"), gates=list(_gates(windows, history, loops, frequencies, time)))


def example():
    """Two colors, two sheet temperatures, independent unfolded vacuum legs."""
    job = net.example()
    first, = job["carriers"]
    second = deepcopy(first)
    second["wavelength_nm"] = 603
    job["carriers"].append(second)
    for carrier in job["carriers"]:
        for j, path in enumerate(carrier["paths"]):
            channel = path["channel"] = deepcopy(path["channel"])
            channel["project"]["components"][0]["source"]["wavelength_nm"] = carrier["wavelength_nm"]
            channel["project"]["observations"][0]["pose"]["position_mm"][0] = (.063, .087)[j]
            path["motion"] = {"D": j}
    job["motion_mm_K"] = [[[0, 2e-5], [0, 0], [0, 0]], [[1e-5, 0], [0, 0], [0, 0]]]
    for k, frame in enumerate(job["frames"]):
        frame["offset_mm"] = [[k*.0001, 0, 0], [k*.0002, 0, 0]]
        frame["source"].append([[0, .4*int(k < 2)], [0, 0]])
    job["windows"][0]["analyzers"].append([[1, 0]])
    job["max_products"] = 10000
    return job


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
