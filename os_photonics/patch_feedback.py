"""Temperature-dependent modal circuits with charge storage and a parallel RC load."""
import json
import math
from pathlib import Path
import sys

from scipy.linalg import expm
from scipy.optimize import brentq

from . import patch_circuit as circuit, patch_conjugate as p1, patch_link
from .rcwa import _real, _pairs, np


def _load(current, voltage, generation, dt, tau, resistance, capacitance):
    # State in volts [R Q/tau, V, R G]. Integrate products as well as
    # amplitudes, including when the collection and load poles coincide.
    a, b = dt/tau, dt/(resistance*capacitance)
    A = np.array([[-a, 0., a], [b, -b, 0.], [0., 0., 0.]])
    x = np.array([current*resistance, voltage, generation*resistance])
    y = expm(A)@x
    moments = np.zeros((11, 11))
    moments[:9, :9] = np.kron(A, np.eye(3))+np.kron(np.eye(3), A)
    moments[9, 1] = moments[10, 4] = 1.
    work, load = (expm(moments)[9:, :9]@np.kron(x, x))*(dt/resistance)
    # Monotonic current means at most one interior voltage extremum.
    peak = max(voltage, y[1])
    if x[0] > voltage and y[0] < y[1]:
        t = brentq(lambda r: np.array([1., -1., 0.])@expm(A*r)@x, 0., 1.)
        peak = max(peak, (expm(A*t)@x)[1])
    return dict(end_A=float(y[0]/resistance), end_V=float(y[1]), peak_V=float(peak),
                work_J=float(work), load_J=float(load))


class _Feedback(circuit._Circuit):
    def prepare(self, job, dt):
        super().prepare(job, dt)
        self.net = job["network"]
        self.start, self.model = circuit._network(self.guides, **self.net)
        self.ref = _real(job["reference_K"])
        self.lo, self.hi = map(_real, job["valid_K"])
        if not self.lo <= self.ref <= self.hi or not self.inside(self.start):
            raise ValueError("invalid external temperature range")
        self.volts = _real(job["carrier_J_C"])
        self.R = _real(job["resistance_ohm"])
        self.C = _real(job["capacitance_F"])
        self.terminal = job["terminal_node"]
        if type(self.terminal) != int or not 0 <= self.terminal < len(self.start):
            raise ValueError("invalid terminal node")
        if max(self.scale)*self.volts > 1:
            raise ValueError("carrier energy exceeds absorbed optical power")
        self.base = dict(launch=self.launch, collect=self.collect)
        self.rotations = job["rotations"]
        for name in self.base:
            if len(self.rotations[name]) != len(self.guides):
                raise ValueError("supply mixer rotations per line")
        self.slopes = []
        for row in self.guides:
            slopes = []
            for path in row:
                loss = np.array([_real(k, False) for k in path["dalpha_per_mK"]])
                phase = np.array([_real(k, False) for k in path["phase_rad_mK"]])
                if loss.shape != (len(path["length_m"]),) or phase.shape != loss.shape:
                    raise ValueError("one loss and phase slope per segment")
                if any(np.min(path["alpha_per_m"]+loss*(t-self.ref)) < 0
                       for t in (self.lo, self.hi)):
                    raise ValueError("loss law allows gain")
                slopes.append((loss, phase))
            self.slopes.append(slopes)
        self.configure(self.start)

    def inside(self, temperature):
        return all(self.lo <= t <= self.hi for t in temperature)

    def configure(self, temperature):
        delta = np.asarray(temperature)-self.ref
        for name, base in self.base.items():
            mixers = []
            for i, (matrix, loss) in enumerate(base):
                hot = matrix.copy()
                for j, k, slope in self.rotations[name][i]:
                    if not (type(j) == type(k) == int and 0 <= j < k < len(matrix)):
                        raise ValueError("expected ordered distinct mode indices")
                    angle = _real(slope, False)*delta[self.net[name+"_nodes"][i]]
                    c, s = math.cos(angle), math.sin(angle)
                    hot[[j, k]] = np.array([[c, -s], [s, c]])@hot[[j, k]]
                mixers.append((hot, loss))
            setattr(self, name, mixers)
        for i, row in enumerate(self.guides):
            for j, path in enumerate(row):
                loss, phase = self.slopes[i][j]
                d = delta[self.net["segment_nodes"][i][j]]
                length = np.asarray(path["length_m"])
                depth = length*(path["alpha_per_m"]+loss*d)
                self.cells[i][j] = (np.exp(-depth/2+1j*length*phase*d), -np.expm1(-depth))

    def empty(self):
        return dict(waves=super().empty(), temperature_K=self.start.tolist(), current_A=0., voltage_V=0.)

    def energy(self, state, dt):
        return super().energy(state["waves"], dt)

    def arrivals(self, state):
        self.configure(state["temperature_K"])
        return self._tick(state["waves"])[0], None

    def extract(self, ledger, parts, results, keep):
        # Only mapped receiver power is eligible for extraction.
        mask = keep & np.array([p["box"] in self.receiver for p in parts])
        absorbed = np.array([r["fine"]["part_W"] for r in results])
        rates = np.asarray(self.scale)@absorbed[:, mask]
        heat = absorbed.sum(0)
        heat[mask] -= self.volts*rates
        ledger["mapped_generation_A"] = float(rates.sum())
        return heat

    def receive(self, step, fields, tets):
        patch_link._Link.receive(self, step, fields, tets)
        ledger = step["ledger"]
        ledger["receiver"]["generation_A"] = ledger["mapped_generation_A"]

    def forward(self, state, step):
        T = np.asarray(state["temperature_K"])
        self.configure(T)
        _, waves = self._tick(state["waves"], step)
        ledger = step["ledger"]
        g = ledger["mapped_generation_A"]
        electric = _load(state["current_A"], state["voltage_V"], g, self.dt, self.tau, self.R, self.C)
        ledger["electric"] = electric
        if electric["peak_V"] > self.volts:
            step["status"] = "outside_collection_voltage"
            return
        x = self.dt/self.tau
        decay = -math.expm1(-x)
        fraction = 1-decay/x if x > 1e-4 else x*(.5-x*(1/6-x/24))
        emitted = state["current_A"]*self.tau*decay + g*self.dt*fraction
        heat = self.volts*emitted-electric["work_J"]
        electric.update(released_C=emitted, terminal_J=heat)
        power = np.zeros(len(T))
        power[self.terminal] += heat/self.dt
        for i, row in enumerate(ledger["circuit"]):
            for name in self.base:
                power[self.net[name+"_nodes"][i]] += row[name+"_W"]
            for nodes, values in zip(self.net["segment_nodes"][i], row["segment_W"]):
                np.add.at(power, nodes, values)
        end, balance = p1._advance(self.model, T, power, self.net["bath_K"], self.dt)
        ledger["external"] = dict(used_K=T.tolist(), end_K=end.tolist(), power_W=power.tolist(), **balance)
        if not self.inside(end):
            step["status"] = "outside_network_temperature"
        return dict(waves=waves, temperature_K=end.tolist(), current_A=electric["end_A"],
                    voltage_V=electric["end_V"])

    def advance(self, state, a, b):
        return self.forward(self.forward(state, a), b)


def response(*, temperature_K, offset_rad_s, **job):
    """Frozen external transfer, one entry per line, without common carrier phase."""
    model = _Feedback()
    model.prepare(job, _real(job["step_s"])/2)
    temperature = list(map(_real, temperature_K))
    if len(temperature) != len(model.start) or not model.inside(temperature):
        raise ValueError("one valid temperature per external node")
    model.configure(temperature)
    lines = []
    for i, row in enumerate(model.guides):
        columns = []
        for j, path in enumerate(row):
            gain = np.prod(model.cells[i][j][0])
            samples = patch_link.response(path=path["timing"], step_s=job["step_s"],
                                          offset_rad_s=offset_rad_s)
            columns.append([gain*complex(*s["transfer"]) for s in samples])
        lines.append([dict(offset_rad_s=w, transfer=_pairs(
            (model.collect[i][0]*h)@model.launch[i][0])) for w, h in zip(offset_rad_s, zip(*columns))])
    return lines


def _run(job, directory=None, pairs=None):
    model = _Feedback()
    result = circuit._run(job, directory, pairs, model)
    e = result["energy"]
    state = result["state"]["flight"]
    def total(section, key):
        return math.fsum(step["ledger"][section][key] for step in result["history"])
    e.update(external_stored_J=float(model.model[0]@(state["temperature_K"]-model.start)),
             external_environment_J=total("external", "environment_J"),
             terminal_J=total("electric", "terminal_J"), work_J=total("electric", "work_J"),
             load_J=total("electric", "load_J"), capacitor_J=.5*model.C*state["voltage_V"]**2,
             carrier_J=model.volts*model.tau*state["current_A"])
    e["external_residual_J"] = (e["guide_J"]+e["junction_J"]+e["terminal_J"]
                                -e["external_stored_J"]-e["external_environment_J"])
    e["electrical_residual_J"] = e["work_J"]-e["load_J"]-e["capacitor_J"]
    e["carrier_residual_J"] = (model.volts*result["charge"]["generated_C"]
                               -e["carrier_J"]-e["terminal_J"]-e["work_J"])
    e["residual_J"] = e["source_J"]-math.fsum(e[k+"_J"] for k in (
        "reflected", "negative_z", "positive_z", "omitted", "stored", "environment", "in_flight",
        "dispersive", "external_stored", "external_environment", "carrier", "load", "capacitor"))
    return result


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
    job = circuit.example()
    for row in job["guides"]:
        for path in row:
            n = len(path["length_m"])
            path.update(dalpha_per_mK=[.08]*n, phase_rad_mK=[.9]*n)
    job.update(physics_source="OS Physics 764f89b54e29fc1fdc2b8b5a288bfebc0af635ec",
               reference_K=300., valid_K=[290., 320.], carrier_J_C=.65, resistance_ohm=2e6,
               capacitance_F=1.5e-16, terminal_node=2,
               rotations=dict(launch=[[[0, 1, .1]], [[0, 1, -.2]]],
                              collect=[[[0, 1, -.3]], [[0, 1, .2]]]),
               network=dict(initial_K=[300.]*3, capacity_J_K=[1e-14]*3, bath_K=300.,
                            edges_W_K=[[0,1,1e-5],[1,2,1e-5]], sink_W_K=[0.,0.,1e-6],
                            launch_nodes=[0,0], collect_nodes=[2,2],
                            segment_nodes=[[[1,2],[1,1,2]],[[1,1,2],[1,2]]]))
    return job


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
