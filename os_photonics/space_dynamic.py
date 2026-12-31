"""Causal dispersive optical loops with a sampled thermal junction."""
from heapq import heappop, heappush
import json
import sys

import numpy as np

from . import space_comb
from .space_guide import _real, _complex, _pairs
from .space_paths import C


def _power(x):
    return float(np.vdot(x, x).real)


def _taps(channel, n, m, filters):
    # FIR acts on launch modes before the existing propagation and routing.
    if filters is None:
        filters = [dict(delay_s=0., matrix=_pairs(np.eye(n)))]
    if not filters:
        raise ValueError("need nonempty FIR")
    taps = {}
    for item in filters:
        dt = float(_real(item["delay_s"], ()))
        if dt < 0:
            raise ValueError("negative filter delay")
        fir = _complex(item["matrix"], (n, n))
        for tap in channel["taps"]:
            delay = tap["delay_s"]+dt
            if not np.isfinite(delay):
                raise ValueError("invalid combined delay")
            matrix = _complex(tap["matrix"], (n+m, n))@fir
            taps[delay] = taps.get(delay, 0.)+matrix
    norms = [float(np.linalg.norm(a, 2)) for a in taps.values()]
    if not sum(norms) <= 1+1e-10:
        raise ValueError("dispersive passivity unresolved by sum of norms")
    # Split launch power among ideal delays. Normalizing the weights
    # leaves a contractive output combiner by Cauchy-Schwarz.
    total = sum(norms)
    return [(delay, a, norm/total if total else 1/len(taps))
            for (delay, a), norm in zip(taps.items(), norms)]


class _Loop:
    def __init__(self, channel, n, m, count, matrices, filters):
        self.n, self.m = n, m
        self.table = _complex(matrices, (count, 2*n, 2*n))
        if np.any(np.linalg.norm(self.table, 2, axis=(1, 2)) > 1+1e-12):
            raise ValueError("active junction")
        self.taps = _taps(channel, n, m, filters)
        self.delayed = np.zeros((len(self.taps), n), complex)
        self.last = np.zeros(n, complex)

    def step(self, source, k, fraction):
        arrived = np.zeros(self.n+self.m, complex)
        delayed_W = 0.
        for (delay, a, weight), x in zip(self.taps, self.delayed):
            arrived += a@x
            delayed_W += weight*_power(x)
        incident = np.concatenate([source, arrived[:self.n]])
        scattered = ((1-fraction)*self.table[k]+fraction*self.table[k+1])@incident
        launch, dump = np.split(scattered, 2)
        read = arrived[self.n:]
        powers = np.array([_power(source), _power(read), _power(dump),
                           _power(incident)-_power(scattered),
                           delayed_W-_power(arrived), _power(launch)-delayed_W])
        fields = dict(launch=_pairs(launch), read=_pairs(read), dump=_pairs(dump),
                      feedback=_pairs(arrived[:self.n]))
        return launch, powers, fields


def _gates(windows, history, loops, frequencies, stop):
    for window in windows:
        lo, hi = _real(window["gate_s"], (2,))
        if not 0 <= lo < hi <= stop or len(window["analyzers"]) != len(loops):
            raise ValueError("need in-range gate and one analyzer per carrier")
        rows = [_complex(v, (loop.m,)) for v, loop in zip(window["analyzers"], loops)]
        if any(np.linalg.norm(v) > 1+1e-12 for v in rows):
            raise ValueError("active analyzer")
        energy = np.zeros((len(rows), len(rows)))
        for row in history:
            a, b = max(lo, row["start_s"]), min(hi, row["end_s"])
            if b <= a:
                continue
            field = np.asarray([np.vdot(v, _complex(r["read"], v.shape))
                                for v, r in zip(rows, row["carriers"])])
            energy += space_comb._energy(frequencies, field, np.zeros_like(field),
                                         (a+b)/2, (b-a)/2)
        yield dict(gate_s=[lo, hi], energy_J=energy.sum(), pair_J=energy.tolist(),
                   carrier_J=np.diag(energy).tolist(), beat_J=energy.sum()-np.trace(energy))


def solve(*, bench, temperature_K, couplers, frames, max_products, windows,
          thermal=None, filters=None):
    """Propagate right-continuous steps with zero prehistory up to the last frame."""
    space_comb.validate(bench)
    grid = _real(temperature_K, (len(temperature_K),))
    if len(grid) < 2 or grid[0] <= 0 or np.any(np.diff(grid) <= 0):
        raise ValueError("need increasing positive junction temperatures")
    if type(max_products) is not int or max_products < 1:
        raise ValueError("need positive max_products")
    count = len(bench["comb"])
    if filters is None:
        filters = [None]*count
    if len(couplers) != count or len(filters) != count:
        raise ValueError("need junction and FIR per carrier")
    setup = sum(len(c["taps"])*(1 if f is None else len(f))
                for c, f in zip(bench["comb"], filters))
    if setup > max_products:
        return dict(status="unresolved_budget", history=[], through_s=0., products=0,
                    setup_products=setup)
    loops = [_Loop(c, n, m, len(grid), couplers[i], filters[i])
             for i, (c, _, n, m) in enumerate(space_comb._groups(bench))]
    frequencies = np.array([2*np.pi*C*1e6/c["wavelength_nm"] for c in bench["comb"]])
    times = _real([f["end_s"] for f in frames], (len(frames),))
    if not len(times) or times[0] <= 0 or np.any(np.diff(times) <= 0):
        raise ValueError("need increasing positive frame endpoints")
    if thermal is not None:
        temp, bath, capacity, conductance, fraction = _real(
            [thermal[k] for k in ("initial_K", "bath_K", "capacity_J_K",
                                  "conductance_W_K", "heat_fraction")], (5,))
        if min(temp, bath, capacity) <= 0 or conductance < 0 or not 0 <= fraction <= 1:
            raise ValueError("invalid thermal node")
    queue, history = [], []
    products = setup
    time = 0.
    totals = np.zeros(6)
    compensation = np.zeros(6)
    keys = ("source_J", "read_J", "dump_J", "junction_loss_J", "bench_gap_J", "in_flight_J")

    def report(status):
        budget = dict(zip(keys, totals))
        budget["residual_J"] = totals[0]-sum(totals[1:])
        return dict(status=status, history=history, through_s=time, products=products,
                    budget=budget, temperature_K=temp, setup_products=setup)

    for frame, end in zip(frames, times):
        expected = {"end_s", "source"} if thermal is not None else {"end_s", "source", "temperature_K"}
        if set(frame) != expected or len(frame["source"]) != count:
            raise ValueError("need per-carrier source and exactly one temperature model")
        if thermal is None:
            temp = float(_real(frame["temperature_K"], ()))
        if not grid[0] <= temp <= grid[-1]:
            return report("uncovered_temperature")
        held = temp
        k = max(0, np.searchsorted(grid, held)-1)
        alpha = (held-grid[k])/(grid[k+1]-grid[k])
        sources = [_complex(v, (loop.n,)) for v, loop in zip(frame["source"], loops)]
        while time < end:
            while queue and queue[0][0] == time:
                _, _, i, j, x = heappop(queue)
                loops[i].delayed[j] = x
            work = sum(len(loop.taps) for loop in loops)
            if products+work > max_products:
                return report("unresolved_budget")
            carriers = []
            powers = np.zeros(6)
            for i, loop in enumerate(loops):
                launch, p, fields = loop.step(sources[i], k, alpha)
                products += len(loop.taps)
                powers += p
                carriers.append(fields)
                if np.array_equal(loop.last, launch):
                    continue
                loop.last = launch
                for j, (delay, _, _) in enumerate(loop.taps):
                    arrival = time+delay
                    if arrival <= time:
                        return report("unresolved_clock")
                    if arrival < times[-1]:
                        heappush(queue, (arrival, products, i, j, launch))
            until = min(end, queue[0][0]) if queue else end
            dt = until-time
            increment = dt*powers-compensation
            updated = totals+increment
            compensation = (updated-totals)-increment
            totals = updated
            if thermal is not None:
                heat = fraction*powers[3]
                # Exact constant-power thermal step. Hold optical response
                # fixed until the next frame, even across delayed arrivals.
                if conductance:
                    temp += -np.expm1(-dt*conductance/capacity)*(bath-temp+heat/conductance)
                else:
                    temp += heat*dt/capacity
            history.append(dict(start_s=time, end_s=until, carriers=carriers,
                                held_K=held, end_K=temp, junction_loss_W=powers[3]))
            time = until
    return dict(report("solved"), gates=list(_gates(windows, history, loops, frequencies, time)))


def example():
    """Synthetic single-mode instrument with two dispersive paths."""
    modes = _pairs(np.array([[[[1., 0.]]]]))
    bench = dict(windows=[dict(modes=modes)]*2, comb=[dict(wavelength_nm=600,
                 taps=[dict(delay_s=2e-13, matrix=_pairs(np.array([[.4j], [.5]])))])])
    return dict(bench=bench, temperature_K=[300, 310],
                couplers=[_pairs(np.array([[[.6, .6], [.6, -.6]], [[.5, .3j], [.2j, .4]]]))],
                filters=[[dict(delay_s=t, matrix=_pairs(np.array([[a]])))
                          for t, a in [(0., .6), (5e-14, .4j)]]],
                frames=[dict(end_s=s, source=[[[a, 0]]], temperature_K=t)
                        for s, a, t in [(4e-13, 1, 300), (1e-12, 0, 310)]],
                max_products=10000, windows=[dict(gate_s=[0, 1e-12], analyzers=[[[1, 0]]])])


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
