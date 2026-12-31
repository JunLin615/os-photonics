"""Retarded optical graph with sampled passive interfaces and coupled heat."""
from heapq import heappush, heappop
import json
import sys

import numpy as np
from scipy.linalg import eigh

from . import space_comb
from .space_dynamic import _gates, _power, _taps
from .space_guide import _complex, _pairs, _real
from .space_paths import C


def _index(i, size):
    if type(i) is not int or not 0 <= i < size:
        raise ValueError("invalid thermal zone")
    return i


class _Thermal:
    def __init__(self, zones, links):
        n = len(zones)
        if not n:
            raise ValueError("need thermal zones")
        self.T, self.bath, capacity, self.g = _real([
            [z[k] for z in zones] for k in
            ("initial_K", "bath_K", "capacity_J_K", "conductance_W_K")], (4, n))
        if min(self.T.min(), self.bath.min(), capacity.min()) <= 0 or self.g.min() < 0:
            raise ValueError("invalid thermal zone")
        self.root = np.sqrt(capacity)
        self.K = np.diag(self.g)
        for i, j, g in links:
            _index(i, n)
            _index(j, n)
            if i == j or _real(g, ()) <= 0:
                raise ValueError("invalid thermal link")
            self.K[i, i] += g
            self.K[j, j] += g
            self.K[i, j] -= g
            self.K[j, i] -= g
        rates, Q = eigh(self.K/self.root[:, None]/self.root)
        self.rates = np.maximum(rates, 0)
        self.V = Q/self.root[:, None]
        self.initial = self.T.copy()
        self.absorbed = np.zeros(n)
        self.rejected = np.zeros(n)
        self.exchange = np.zeros(n)

    def advance(self, heat, dt):
        # Integrate both T and its integral for independent bath and link budgets.
        x = self.rates*dt
        first = np.divide(-np.expm1(-x), x, out=np.ones_like(x), where=x != 0)
        second = np.divide(1-first, x, out=.5-x/6+x*x/24, where=x > 1e-4)
        force = self.V.T@(heat+self.g*self.bath-self.K@self.T)
        integral = dt*(self.T+self.V@(dt*second*force))
        self.T += self.V@(dt*first*force)
        self.absorbed += heat*dt
        self.rejected += self.g*(integral-self.bath*dt)
        self.exchange += self.K@integral-self.g*integral

    def report(self):
        stored = self.root**2*(self.T-self.initial)
        return dict(absorbed_J=self.absorbed.tolist(), stored_J=stored.tolist(),
                    bath_J=self.rejected.tolist(), net_export_J=self.exchange.tolist(),
                    residual_J=(self.absorbed-stored-self.rejected-self.exchange).tolist())


class _Interface:
    def __init__(self, spec, count):
        self.zone = _index(spec["zone"], count)
        self.inputs, self.outputs = spec["inputs"], spec["outputs"]
        self.sinks = [_index(i, count) for i in spec["absorb"]]
        self.grid = _real(spec["temperature_K"], (len(spec["temperature_K"]),))
        if len(self.grid) < 2 or self.grid[0] <= 0 or np.any(np.diff(self.grid) <= 0):
            raise ValueError("need increasing temperature grid")
        n, m = len(self.inputs), len(self.outputs)
        if not n or ("sheet" in spec) == ("matrix" in spec):
            raise ValueError("need incident ports and one interface law")
        if "sheet" in spec:
            if (n, m, self.sinks) != (2, 2, [self.zone]):
                raise ValueError("sheet needs two ports and one local loss")
            self.sheet = _complex(spec["sheet"], self.grid.shape)
            if np.any(self.sheet.real < 0):
                raise ValueError("active sheet")
        else:
            self.sheet = None
            self.table = _complex(spec["matrix"], (len(self.grid), m+len(self.sinks), n))
            if np.any(np.linalg.norm(self.table, 2, axis=(1, 2)) > 1+1e-12):
                raise ValueError("active interface or double counted absorption")

    def update(self, T):
        t = T[self.zone]
        if not self.grid[0] <= t <= self.grid[-1]:
            return False
        if self.sheet is not None:
            y = np.interp(t, self.grid, self.sheet)
            # Vacuum sheet: continuous E, H jump proportional to E.
            a = 2/(2+y)
            b = np.sqrt(y.real)*a
            self.S = np.array([[a-1, a], [a, a-1], [b, b]])
        else:
            k = max(0, np.searchsorted(self.grid, t)-1)
            f = (t-self.grid[k])/(self.grid[k+1]-self.grid[k])
            self.S = (1-f)*self.table[k]+f*self.table[k+1]
        return True


def _ports(labels):
    if any(type(k) is not str or not k for k in labels) or len(set(labels)) != len(labels):
        raise ValueError("need distinct named ports on each side")
    return set(labels)


class _SetupLimit(Exception):
    pass


class _Carrier:
    def __init__(self, spec, count, remaining, compiler=None):
        self.sources, self.read, self.dump = (spec[k] for k in ("sources", "read", "dump"))
        self.m = len(self.read)
        self.wave = float(_real(spec["wavelength_nm"], ()))
        self.nodes = [_Interface(s, count) for s in spec["interfaces"]]
        self.branches = []
        self.paths = []
        self.delays = []
        self.setup = 0
        inputs = list(self.sources)
        outputs = self.read+self.dump
        if not self.m or not self.sources or not spec["paths"]:
            raise ValueError("need source, path and read ports")
        for path in spec["paths"]:
            emit, receive = path["emit"], path["receive"]
            inputs.extend(receive)
            outputs.extend(emit)
            n, m = len(emit), len(receive)
            ch = path["channel"]
            if len(ch["launch"]) != n or len(ch["collect"]) != m:
                raise ValueError("path port count")
            routing = _pairs(np.vstack([np.zeros((n, m)), np.eye(m)]))
            if compiler is None:
                c, = space_comb.bench(channels=[dict(**ch, wavelength_nm=self.wave,
                                                     routing=routing)])["comb"]
            else:
                if path.get("filters") is not None:
                    raise ValueError("swept paths require direct launch")
                c = compiler(**ch, wavelength_nm=self.wave, routing=routing)
            self.branches.append(c.get("branches", ch.get("branches")))
            fir = path.get("filters")
            self.setup += len(c["taps"])*(1 if fir is None else len(fir))
            if self.setup > remaining:
                raise _SetupLimit(self.setup)
            if "allocation" in c:
                taps = c["allocation"]
                receive = receive+c["sinks"]
            else:
                taps = _taps(c, n, m, fir)
            line = []
            for delay, A, weight in taps:
                line.append((delay, A[n:], weight, len(self.delays)))
                self.delays.append(np.zeros(n, complex))
            self.paths.append((emit, receive, line, np.zeros(n, complex)))
        if (_ports(inputs) != _ports([p for node in self.nodes for p in node.inputs])
                or _ports(outputs) != _ports([p for node in self.nodes for p in node.outputs])):
            raise ValueError("interface ports must cover all paths and external ports")

    def step(self, source, heat):
        incident = dict(zip(self.sources, source))
        gap = storage = 0.
        for _, receive, line, _ in self.paths:
            field = sum(A@self.delays[j] for _, A, _, j in line)
            allocated = sum(w*_power(self.delays[j]) for _, _, w, j in line)
            gap += allocated-_power(field)
            storage -= allocated
            incident.update(zip(receive, field))
        outgoing, losses, unassigned = self.scatter(incident, heat)
        changes = []
        launches = []
        for emit, _, line, previous in self.paths:
            launch = np.array([outgoing[p] for p in emit])
            storage += _power(launch)
            launches.append(_pairs(launch))
            if not np.array_equal(previous, launch):
                previous[:] = launch
                changes.extend((d, j, launch) for d, _, _, j in line)
        read = np.array([outgoing[p] for p in self.read])
        dump = np.array([outgoing[p] for p in self.dump])
        return (dict(read=_pairs(read), dump=_pairs(dump), launches=launches,
                     absorbed_W=losses),
                [_power(source), _power(read), _power(dump), unassigned, gap, storage], changes)

    def scatter(self, incident, heat):
        unassigned = 0.
        outgoing = {}
        losses = []
        for node in self.nodes:
            x = np.array([incident[p] for p in node.inputs])
            y = node.S@x
            outgoing.update(zip(node.outputs, y))
            watts = abs(y[len(node.outputs):])**2
            np.add.at(heat, node.sinks, watts)
            losses.append(watts.tolist())
            unassigned += _power(x)-_power(y)
        return outgoing, losses, unassigned


def solve(*, carriers, frames, zones, links, windows, max_products):
    """Compile native paths and integrate a causal, initially dark graph."""
    if type(max_products) is not int or max_products < 1:
        raise ValueError("need positive max_products")
    thermal = _Thermal(zones, links)
    loops = []
    setup = 0
    for spec in carriers:
        try:
            loop = _Carrier(spec, len(zones), max_products-setup)
        except _SetupLimit as limit:
            return dict(status="unresolved_budget", history=[], through_s=0.,
                        setup_lower_bound=setup+limit.args[0])
        setup += loop.setup
        loops.append(loop)
    if not loops or len({c.wave for c in loops}) != len(loops):
        raise ValueError("need distinct carriers")
    frequencies = np.array([2*np.pi*C*1e6/c.wave for c in loops])
    times = _real([f["end_s"] for f in frames], (len(frames),))
    if not len(times) or times[0] <= 0 or np.any(np.diff(times) <= 0):
        raise ValueError("need increasing positive frame endpoints")
    history, queue = [], []
    time = 0.
    keys = ("source_J", "read_J", "dump_J", "unassigned_J", "bench_gap_J", "in_flight_J")
    totals = np.zeros(len(keys))
    work = sum(len(c.delays)+len(c.nodes) for c in loops)
    products = setup

    def report(status):
        budget = dict(zip(keys, totals), absorbed_J=thermal.absorbed.sum())
        budget["residual_J"] = totals[0]-totals[1:].sum()-budget["absorbed_J"]
        return dict(status=status, history=history, through_s=time, products=products,
                    setup_products=setup, budget=budget, thermal=thermal.report(),
                    temperature_K=thermal.T.tolist())

    for frame, end in zip(frames, times):
        if set(frame) != {"end_s", "source"} or len(frame["source"]) != len(loops):
            raise ValueError("need one drive per carrier")
        sources = [_complex(v, (len(c.sources),)) for c, v in zip(loops, frame["source"])]
        held = thermal.T.tolist()
        if not all(node.update(held) for c in loops for node in c.nodes):
            return report("uncovered_temperature")
        while time < end:
            if products+work > max_products:
                return report("unresolved_budget")
            while queue and queue[0][0] == time:
                _, _, i, j, x = heappop(queue)
                loops[i].delays[j] = x
            heat = np.zeros(len(zones))
            fields = []
            powers = np.zeros(len(keys))
            products += work
            for i, c in enumerate(loops):
                result, p, changes = c.step(sources[i], heat)
                fields.append(result)
                powers += p
                for delay, j, launch in changes:
                    arrival = time+delay
                    if arrival <= time:
                        return report("unresolved_clock")
                    if arrival < times[-1]:
                        heappush(queue, (arrival, products, i, j, launch))
            until = min(end, queue[0][0]) if queue else end
            dt = until-time
            totals += dt*powers
            thermal.advance(heat, dt)
            history.append(dict(start_s=time, end_s=until, carriers=fields,
                                held_K=held, end_K=thermal.T.tolist(), heat_W=heat.tolist()))
            time = until
    return dict(report("solved"), gates=list(_gates(windows, history, loops, frequencies, time)))


def example():
    """Synthetic normal-incidence two-sheet resonator, equal one-way delays."""
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot

    source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
    sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
    project = ProjectSnapshot(components=(source,), observations=(sensor,))
    modes = _pairs(np.array([[[[1., 0.]]]]))
    channel = dict(source="A", observation="D", pitch_nm=400, launch=modes, collect=modes,
                   project=project.model_dump(mode="json", by_alias=True),
                   discovery=dict(max_hits=1, max_reflections=0))
    paths = [dict(emit=[p], receive=[q], channel=channel) for p, q in [("a", "b"), ("c", "d")]]
    sheets = [dict(zone=i, inputs=x, outputs=y, absorb=[i], temperature_K=[300, 310],
                   sheet=[[1., 0.], [3., 0.]])
              for i, x, y in [(0, ["in", "d"], ["out", "a"]), (1, ["b", "ref"], ["c", "D"])]]
    carrier = dict(wavelength_nm=600, paths=paths, interfaces=sheets,
                   sources=["in", "ref"], read=["D"], dump=["out"])
    dt = .06/C
    zones = [dict(initial_K=300, bath_K=300, capacity_J_K=2e-13, conductance_W_K=.1)]*2
    return dict(carriers=[carrier], zones=zones, links=[[0, 1, .2]], max_products=1000,
                frames=[dict(end_s=k*dt, source=[[[int(k <= 3), 0], [0, 0]]])
                        for k in range(1, 7)],
                windows=[dict(gate_s=[0, 6*dt], analyzers=[[[1, 0]]])])


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
