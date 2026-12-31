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
from .space_transit import _rigid_pose, _signature, _Unresolved
from scipy.spatial.transform import Rotation


def _place(spec, offsets, rotations=None, pivots=None):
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
                    if rotations is None:
                        xyz = _real(pose["position_mm"], (3,))+offsets[index]
                        pose["position_mm"] = xyz.tolist()
                    else:
                        if item.get("device_id") is not None:
                            raise ValueError("rotate the parent of an attached observation")
                        pivot = pivots[index]
                        _rigid_pose(pose, pivot, pivot+offsets[index], rotations[index])
                    placed[name] = pose["position_mm"]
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
        gram = None
        allocated = 0.
        for y, power, metric in packets.values():
            field += y
            allocated += power
            gram = metric.copy() if gram is None else gram+metric
        # Mixed generations can have a different contraction than either
        # frozen operator. Do not certify an overtaking gain as passive.
        bound = 0.
        if gram is not None:
            bound = float(gram.real.max() if gram.ndim == 1 else np.linalg.eigvalsh(gram)[-1])
        if bound > (1+1e-10)**2:
            return dict(receive=names, packets=list(packets), squared_gain_bound=bound)
        incident.update(zip(names, field))
        arrived += allocated
        gap += allocated-_power(field)
    return incident, arrived, gap


def solve(*, carriers, frames, zones, links, windows, max_products, motion_mm_K,
          stop_at=None, resume=None, swept=False, exposure=False):
    """Place native projects at frame starts. Zero field before time zero."""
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

    first = 0
    last = len(frames) if stop_at is None else stop_at
    if type(last) is not int or not 0 < last <= len(frames):
        raise ValueError("invalid stop_at")
    if resume is not None or last < len(frames):
        signature = _signature(dict(carriers=carriers, frames=frames, zones=zones, links=links,
                                    motion_mm_K=motion_mm_K, version=3 if exposure else (2 if swept else 1)))
    if resume is not None:
        state = deepcopy(resume)
        digest = state.pop("digest")
        if (_signature(state) != digest or state["job"] != signature
                or not 0 < state["frame"] < last):
            raise ValueError("invalid checkpoint or changed optical network")
        first, products = state["frame"], state["products"]
        time = times[first-1]
        history, geometry, flights = state["history"], state["geometry"], state["flights"]
        totals[:] = state["totals"]
        for key, values in state["thermal"].items():
            getattr(thermal, key)[:] = values
        for k, encoded in state["packets"]:
            f = flights[k]
            i, j = f["carrier"], f["path"]
            a, b = f["arrival_s"]
            m = len(f["field"]) if exposure else len(carriers[i]["paths"][j]["receive"])
            dims = (m,) if exposure and np.ndim(encoded) == 2 else (m, m)
            packet = (_complex(f["field"], (m,)), f["allocated_W"], _complex(encoded, dims))
            if a < time:
                active[i][j][k] = packet
            else:
                heappush(queue, (a, k, i, j, packet))
            heappush(queue, (b, k, i, j, None))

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

    for frame_id in range(first, last):
        frame, end = frames[frame_id], times[frame_id]
        keys_needed = {"end_s", "source", "offset_mm"}
        rotations = pivots = None
        if "rotation_rad" in frame:
            keys_needed.update(("rotation_rad", "pivot_mm"))
            rotations = Rotation.from_rotvec(_real(frame["rotation_rad"], shape))
            pivots = _real(frame["pivot_mm"], shape)
        if set(frame) != keys_needed or len(frame["source"]) != len(carriers):
            raise ValueError("need offsets and one drive per carrier")
        held = thermal.T.tolist()
        offsets = _real(frame["offset_mm"], shape)+response@(thermal.T-thermal.initial)
        loops, sources, paths = [], [], []
        for spec, drive in zip(carriers, frame["source"]):
            moved, poses = _place(spec, offsets, rotations, pivots)
            audit = []
            compiler = None
            if exposure:
                from .space_exposure import _compile
                from functools import partial
                compiler = partial(_compile, start=time, audit=audit, count=len(zones))
            elif swept:
                from .space_sweep import _channel
                from functools import partial
                compiler = partial(_channel, start=time, audit=audit)
            try:
                c = net._Carrier(moved, len(zones), max_products-products, compiler)
            except _Unresolved as err:
                return report(err.args[0], carrier=len(loops), path=len(audit), **err.args[1])
            except net._SetupLimit as limit:
                return report("unresolved_budget", products_lower_bound=products+limit.args[0])
            products += c.setup
            loops.append(c)
            sources.append(_complex(drive, (len(c.sources),)))
            paths.append([dict(position_mm=pose, branches=branches,
                               delays_s=[d for d, _, _, _ in line])
                          for pose, branches, (_, _, line, _) in zip(poses, c.branches, c.paths)])
            for item, trace in zip(paths[-1], audit):
                item["sweep"] = trace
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
                mask_heat = {}
                if exposure:
                    for key, value in incident.items():
                        if isinstance(key, tuple):
                            path, face, zone, _ = key
                            watts = float(abs(value)**2)
                            heat[zone] += watts
                            by_face = mask_heat.setdefault(str(path), {})
                            by_face[face] = by_face.get(face, 0.)+watts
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
                            if isinstance(w, tuple):
                                metric, gram = w
                                until = min(until, time+delay)
                                watts = float(np.vdot(x, metric@x).real)
                                pending.append((i, j, tap, delay, A@x, watts, gram))
                            elif w:
                                until = min(until, time+delay)
                                pending.append((i, j, tap, delay, A@x, power*w, A@A.conj().T/w))
                powers += [_power(source), _power(read), _power(dump), deficit, gap, sent-arrived]
                fields.append(dict(read=_pairs(read), dump=_pairs(dump), launches=launches,
                                   absorbed_W=losses, arriving_W=arrived))
                if exposure:
                    fields[-1]["mask_W"] = mask_heat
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
    if last < len(frames):
        result = report("paused")
        packets = {k: p for paths in active for line in paths for k, p in line.items()}
        packets.update({k: p for _, k, _, _, p in queue if p is not None})
        # Preserve the original accumulation order of active fields.
        state = dict(job=signature, frame=last, products=products, history=history,
                     geometry=geometry, flights=flights, totals=totals.tolist(),
                     thermal={key: getattr(thermal, key).tolist() for key in
                              ("T", "absorbed", "rejected", "exchange")},
                     packets=[[k, _pairs(p[2])] for k, p in packets.items()
                              if flights[k]["arrival_s"][1] > time])
        return dict(result, checkpoint=dict(state, digest=_signature(state)))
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
