"""Passive shell-mode circuits with travelling loss and short-circuit collection."""
import json
import math
from pathlib import Path
import sys

from . import patch_delay, patch_link as link
from .rcwa import _real, _pairs, np
from .yee_modes import _complex


def _junction(pairs, count):
    matrix = _complex(pairs)
    if matrix.shape != (count, count):
        raise ValueError("require a square mixer in ordered modal coordinates")
    _, sigma, vh = np.linalg.svd(matrix)
    if sigma.max() > 1 + 32*np.finfo(float).eps*count:
        raise ValueError("active mixer")
    # Independent matched loss ports in right singular coordinates.
    return matrix, np.sqrt(np.maximum(0, 1-sigma**2))[:, None]*vh


def _mix(junction, incident):
    matrix, loss = junction
    return matrix@incident, float(np.sum(abs(loss@incident)**2))


def _cells(path, count):
    lengths = [_real(x) for x in path["length_m"]]
    alpha = [_real(x, False) for x in path["alpha_per_m"]]
    if len(lengths) != count or len(alpha) != count or min(alpha) < 0:
        raise ValueError("one positive length and nonnegative power attenuation per whole delay tick")
    depth = np.multiply(lengths, alpha)
    return np.exp(-depth/2), -np.expm1(-depth)


def response(*, paths, launch, collect, step_s, offset_rad_s):
    """Outgoing to delayed waves on one line, excluding the common carrier phase."""
    n = len(paths)
    left = _junction(launch, n)[0]
    right = _junction(collect, n)[0]
    columns = []
    for path in paths:
        timing = path["timing"]
        count = link._path(timing, _real(step_s)/2)[0]
        amplitude = np.prod(_cells(path, count)[0])
        samples = link.response(path=timing, step_s=step_s, offset_rad_s=offset_rad_s)
        columns.append([amplitude*complex(*s["transfer"]) for s in samples])
    return [dict(offset_rad_s=w, transfer=_pairs((right*h)@left))
            for w, h in zip(offset_rad_s, zip(*columns))]


def _propagate(config, cells, state, incident):
    # Oldest sample is at the end of the guide. Attenuate the newly
    # launched and still travelling samples at their respective positions.
    fifo = state["fifo"]
    count = config[0]
    x = _complex([_pairs(incident)] + fifo[::-1][:count-1])
    gain, loss = cells
    heat = np.zeros(count)
    heat[:len(x)] = abs(x)**2 * loss[:len(x)]
    wave, updated = link._next(config, state, None)
    updated["fifo"] = _pairs((gain[:len(x)]*x)[::-1])
    return complex(*wave), updated, heat.tolist()


class _Circuit(link._Link):
    def prepare(self, job, dt):
        self.guides = job["guides"]
        timing = [[p["timing"] for p in row] for row in self.guides]
        super().prepare(dict(job, paths=timing), dt)
        if "paths" in job or any(len(job[k]) != len(timing)
                                 for k in ("launch", "collect", "quantum_efficiency")):
            raise ValueError("replace paths with guides and supply mixer pair and efficiency per line")
        self.launch = [_junction(m, len(row)) for m, row in zip(job["launch"], timing)]
        self.collect = [_junction(m, len(row)) for m, row in zip(job["collect"], timing)]
        self.cells = [[_cells(path, conf[0]) for path, conf in zip(row, config)]
                      for row, config in zip(self.guides, self.config)]
        self.scale = []
        for line, eta in zip(job["case"]["lines"], job["quantum_efficiency"]):
            if not 0 <= _real(eta, False) <= 1:
                raise ValueError("expected collection efficiency in [0,1]")
            self.scale.append(eta * 1.602176634e-19 * _real(line["wavelength_nm"]) * 1e-9
                              / (6.62607015e-34 * 299792458))
        self.dt = dt
        self.tau = _real(job["collection_s"])

    def _tick(self, state, step=None):
        sources = None if step is None else [
            step["coarse_outgoing_sqrt_W"],
            [r["ports"]["outgoing_sqrt_W"] for r in step["ledger"]["lines"]]]
        waves, updated, records = [], [], []
        for level, table in enumerate(state):
            waves.append([])
            updated.append([])
            for i, row in enumerate(table):
                # Speculative arrivals cannot depend on the next two launches.
                x = np.zeros(len(row), complex) if sources is None else _complex(sources[level][i])
                driven, start = _mix(self.launch[i], x)
                out, new, heat = zip(*[
                    _propagate(self.config[i][j], self.cells[i][j], cell, driven[j])
                    for j, cell in enumerate(row)])
                y, end = _mix(self.collect[i], np.array(out))
                waves[-1].append(_pairs(y))
                updated[-1].append(list(new))
                if level == 1 and step is not None:
                    records.append(dict(launch_W=start, collect_W=end, segment_W=list(heat),
                                        launched_sqrt_W=_pairs(driven), arriving_sqrt_W=_pairs(np.array(out))))
        if step is not None:
            step["ledger"]["circuit"] = records
        return waves, updated

    def receive(self, step, fields, tets):
        super().receive(step, fields, tets)
        receiver = step["ledger"]["receiver"]
        receiver["generation_A"] = math.fsum(p*s for p, s in zip(
            receiver["absorbed_by_line_W"], self.scale))


def _run(job, directory=None, pairs=None, circuit=None):
    if circuit is None:
        circuit = _Circuit()
    report = patch_delay._run(job, directory, pairs, link=circuit)
    e = report["energy"]
    dt = circuit.dt
    report["sampling"].update(guides=circuit.guides, launch=job["launch"], collect=job["collect"],
                              quantum_efficiency=job["quantum_efficiency"], collection_s=circuit.tau)
    totals = [[np.zeros(len(p["length_m"])) for p in row] for row in circuit.guides]
    junctions, generated, released = [], [], []
    pending = 0.
    x = dt/circuit.tau
    decay = -math.expm1(-x)
    # Average fraction emitted by a constant generation rate in this tick.
    fraction = 1-decay/x if x > 1e-4 else x*(.5-x*(1/6-x/24))
    for step in report["history"]:
        for row, record in zip(totals, step["ledger"]["circuit"]):
            junctions.extend([record["launch_W"]*dt, record["collect_W"]*dt])
            for total, heat in zip(row, record["segment_W"]):
                total += np.multiply(heat, dt)
        receiver = step["ledger"]["receiver"]
        charge = receiver["generation_A"]*dt
        emitted = pending*decay + charge*fraction
        pending = pending*math.exp(-x) + charge*(1-fraction)
        generated.append(charge)
        released.append(emitted)
        receiver.update(mean_current_A=emitted/dt, pending_C=pending)
    report["charge"] = dict(generated_C=math.fsum(generated), released_C=math.fsum(released),
                            pending_C=pending, residual_C=math.fsum(generated)-math.fsum(released)-pending)
    e["segment_J"] = [[a.tolist() for a in row] for row in totals]
    e["guide_J"] = math.fsum(v for row in totals for a in row for v in a)
    e["junction_J"] = math.fsum(junctions)
    e["residual_J"] -= e["guide_J"] + e["junction_J"]
    e["path_residual_J"] = e["flight_change_J"]-math.fsum(e[k] for k in (
        "in_flight_J", "dispersive_J", "guide_J", "junction_J"))
    for name in ("mapped", "omitted"):
        e["receiver_"+name+"_J"] = math.fsum(
            dt*s["ledger"]["receiver"][name+"_W"] for s in report["history"])
    return report


def _network(guides, initial_K, capacity_J_K, edges_W_K, sink_W_K, bath_K,
             launch_nodes, collect_nodes, segment_nodes):
    temperature = np.array([_real(t) for t in initial_K], float)
    mass = np.array([_real(m) for m in capacity_J_K], float)
    sink = np.array([_real(g, False) for g in sink_W_K], float)
    n = len(mass)
    if not n or len(temperature) != n or len(sink) != n or min(sink) < 0:
        raise ValueError("give temperature, capacity and nonnegative bath conductance per node")
    _real(bath_K)

    def check(i):
        if type(i) != int or not 0 <= i < n:
            raise ValueError("invalid thermal node")

    matrix = np.zeros((n, n))
    for i, j, g in edges_W_K:
        check(i)
        check(j)
        if i == j:
            raise ValueError("need two distinct nodes for conduction")
        matrix[np.ix_([i, j], [i, j])] += _real(g)*np.array([[1., -1.], [-1., 1.]])
    if any(len(a) != len(guides) for a in (launch_nodes, collect_nodes, segment_nodes)):
        raise ValueError("one spatial registration per line")
    for i, row in enumerate(guides):
        check(launch_nodes[i])
        check(collect_nodes[i])
        slots = segment_nodes[i]
        if len(slots) != len(row) or any(len(s) != len(p["length_m"]) for s, p in zip(slots, row)):
            raise ValueError("one node per travelling segment")
        for nodes in slots:
            for node in nodes:
                check(node)

    return temperature, (mass, matrix, sink)


def thermal(report, *, initial_K, capacity_J_K, edges_W_K, sink_W_K, bath_K,
            launch_nodes, collect_nodes, segment_nodes):
    """Evolve a registered external thermal network from the accepted optical prefix."""
    from .patch_conjugate import _advance

    temperature, (mass, matrix, sink) = _network(
        report["sampling"]["guides"], initial_K, capacity_J_K, edges_W_K, sink_W_K, bath_K,
        launch_nodes, collect_nodes, segment_nodes)
    history = []
    for step in report["history"]:
        power = np.zeros(len(mass))
        for i, row in enumerate(step["ledger"]["circuit"]):
            power[launch_nodes[i]] += row["launch_W"]
            power[collect_nodes[i]] += row["collect_W"]
            for nodes, heat in zip(segment_nodes[i], row["segment_W"]):
                np.add.at(power, nodes, heat)
        temperature, ledger = _advance((mass, matrix, sink), temperature, power, bath_K,
                                       step["duration_s"])
        history.append(dict(power_W=power.tolist(), end_K=temperature.tolist(), **ledger))
    stored = float(mass@(temperature-initial_K))
    environment = math.fsum(s["environment_J"] for s in history)
    e = report["energy"]
    return dict(status=report["status"], history=history, stored_J=stored, environment_J=environment,
                residual_J=e["guide_J"]+e["junction_J"]-stored-environment)


def solve(**job):
    return _run(job)


def write(directory, *, pairs=None, **job):
    Path(directory).mkdir()
    return _run(job, Path(directory), pairs)


def resume(directory, *, pairs=None, **job):
    if not Path(directory).is_dir():
        raise FileNotFoundError(directory)
    return _run(job, Path(directory), pairs)


def example():
    job = link.example()
    paths = job.pop("paths")
    job["physics_source"] = "OS Physics 36020b17e8504c69ea899087ecb98389385d1471"
    def guide(p):
        n = int(2*p["delay_s"]/job["step_s"])
        return dict(timing=p, length_m=[.04]*n, alpha_per_m=[1.+j for j in range(n)])
    job["guides"] = [[guide(p) for p in row] for row in paths]
    job["launch"] = [[[[.6,0],[0,.7]],[[0,.7],[.6,0]]] for row in paths]
    job["collect"] = [[[[.8,0],[-.6,0]],[[.6,0],[.8,0]]] for row in paths]
    job.update(quantum_efficiency=[.61,.74], collection_s=3e-10)
    return job


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
