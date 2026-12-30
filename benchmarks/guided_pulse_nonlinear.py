"""Nonlinear modal heat check on the six 15D certified pulse trains."""
import json
from functools import lru_cache
from scipy.linalg import expm
from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
from flint import arb
from os_photonics.guided_pulse_cycle import cycle


def helper(module, name):
    path = Path(__file__).resolve().parents[1]/"tests"/(module+".py")
    return run_path(str(path))[name]


network = helper("guided_shift", "network")
absorbed = helper("guided_illuminated", "absorbed")
period = 50000


def trial(power, on, n, steps, limits, method, thermal=None, observations=None):
    matrix, capacity = network(n, [1.]*6) if thermal is None else thermal
    size = len(capacity)
    if method == "modes":
        root = np.sqrt(capacity)
        rates, vectors = np.linalg.eigh(matrix/root[:, None]/root)
        output = vectors/root[:, None]
        pump = output[:n].T*(power/1000)

        def advance(mode, ns, heat=0):
            z = -rates*ns*1e-9
            return np.exp(z)*mode-np.expm1(z)/rates*heat
    else:
        output = np.eye(size)
        pump = output[:, :n]*(power/1000)
        generator = np.zeros((2*size, 2*size))
        generator[:size, :size] = -matrix/capacity[:, None]
        generator[:size, size:] = output/capacity[:, None]

        @lru_cache(maxsize=80)
        def blocks(ns):
            return np.hsplit(expm(generator*(ns*1e-9))[:size], 2)

        def advance(mode, ns, heat=None):
            transfer, source_gain = blocks(ns)
            if heat is None:
                return transfer @ mode
            return transfer @ mode + source_gain @ heat

    offset = [0j]*n

    def temperature(mode):
        rise = output @ mode
        if not np.all((rise >= 0) & (rise <= 20)):
            raise ArithmeticError(f"temperature range {min(rise)} {max(rise)} film {min(rise[:n])}")
        return rise

    def source(mode):
        film = temperature(mode)[:n]
        # Thermal network front first. Optical transfer starts at rear.
        loss = absorbed(film[::-1], 1., offset)
        return pump @ loss[::-1]

    def driven(mode, ns):
        half = advance(mode, ns/2, source(mode))
        return advance(mode, ns, source(half))

    state = np.zeros(size)
    starts = []
    width = on/steps
    for _ in range(32):
        starts.append(temperature(state))
        nodes = [state]
        for _ in range(steps):
            nodes.append(driven(nodes[-1], width))
        state = advance(nodes[-1], period-on)
    starts.append(temperature(state))

    def sample(t):
        t %= period
        if t >= on:
            return temperature(advance(nodes[-1], t-on))
        j = int(t/width)
        return temperature(driven(nodes[j], t-j*width))

    def norm(x):
        return float(np.max(np.abs(x)))

    row = dict(method=method, cells=n, steps=steps, peak_mW=power, on_ns=on)
    row["front_at_off_K"] = float(sample(on)[0])
    if thermal is not None:
        row["front_slice_K"] = float(np.mean(sample(on)[:n//16]))
    if observations is not None:
        observations.extend(temperature(mode) for mode in nodes)
        observations.append(starts[-1])
    row["last_increment_K"] = norm(starts[-1]-starts[-2])
    count = limits[1]["sufficient_cycles"]
    row["startup_K"] = norm(starts[count]-starts[-1])
    row["sample_max_K"] = max(norm(temperature(mode)) for mode in nodes)
    row["rise_margin_K"] = float(arb(limits[1]["rise_K"]))-row["sample_max_K"]
    margins = []
    for lag, bound in limits.items():
        difference = max(norm(sample(t)-sample(t-lag)) for t in (0, lag, on, on+lag))
        row[f"lag_{lag}_K"] = difference
        margins.append(float(arb(bound["phase_K"]))-difference)
    row["min_lag_margin_K"] = min(margins)
    row["checks"] = (row["last_increment_K"] <= 1e-8 and row["startup_K"] <= .001
                     and row["rise_margin_K"] >= 0 and min(margins) >= 0)
    return row


if __name__ == "__main__":
    cases = [(600, 10), (600, 50), (600, 100), (1000, 10), (1000, 50), (2000, 10)]
    for method, (power, on) in product(("modes", "block"), cases):
        limits = {lag: cycle(period_ns=period, peak_mW=power, on_ns=on, lag_ns=lag,
                             target_uK=1000, rate_per_s=20000, segments=256, bits=160)
                  for lag in (1, 5)}
        rows = {}
        for n, steps in product((16, 32), (8, 16)):
            try:
                row = trial(power, on, n, steps, limits, method)
            except ArithmeticError as exc:
                row = dict(method=method, cells=n, steps=steps, peak_mW=power, on_ns=on,
                           checks=False, unresolved=str(exc))
            rows[n, steps] = row
            print(json.dumps(row, allow_nan=False))
        if all("front_at_off_K" in r for r in rows.values()):
            front = {key: r["front_at_off_K"] for key, r in rows.items()}
            spatial = [abs(front[16, k]-front[32, k]) for k in (8, 16)]
            time = [abs(front[k, 8]-front[k, 16]) for k in (16, 32)]
            print(json.dumps(dict(method=method, peak_mW=power, on_ns=on, spatial_K=spatial, time_K=time,
                                  refinement_check=max(spatial+time) <= .01)))
