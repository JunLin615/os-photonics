"""Delayed multicarrier feedback and finite coherent gates."""
import json
import sys

import numpy as np
from scipy.special import spherical_jn

from . import space_feedback, space_paths
from .space_field import _window
from .space_guide import _complex, _pairs, _real


def _angular_taps(paths, output, splitter, index):
    """Sum equal-delay order/pixel terms before applying the norm bound."""
    a = paths[0]["angular"]
    taps = {}
    if a["inverse_cosine"]:
        histories = [p["angular"].get("histories", [p["angular"]]) for p in paths]
        for packet in zip(*histories):
            _angular_blocks(a, packet, output, taps)
    if not taps:
        taps[paths[0]["delay_s"]] = np.zeros((output.shape[1], len(paths)), complex)
    for delay in sorted(taps):
        yield dict(matrix=_pairs(splitter@taps[delay]), delay_s=delay, path_index=index)


def _angular_blocks(a, packet, output, taps):
    slopes = np.asarray(a["inverse_cosine"])
    rays = np.asarray(a["directions"])
    coefficients = np.stack([_complex(p["amplitude_sqrt_W"], (len(slopes), 2))
                             for p in packet], axis=2)
    points = np.asarray(a["offset_mm"]).reshape(-1, 3)
    active = np.asarray(a["active"]).ravel()
    axial = np.asarray(a["axial_s"]).ravel()
    basis = output.reshape(len(points), 2, -1)
    order = np.argsort(slopes)
    for group in np.split(order, np.flatnonzero(np.diff(slopes[order]))+1):
        field = np.zeros((len(points), 2*len(packet)), complex)
        tile = max(1, 262144//len(group))
        v = coefficients[group].reshape(len(group), -1)
        for i in range(0, len(points), tile):
            argument = points[i:i+tile]@rays[group].T
            field[i:i+tile] = np.exp(2j*np.pi*a["cycles_per_mm"]*argument)@v
        field = field.reshape(len(points), 2, -1)
        delay = packet[0]["prior_s"]+axial*slopes[group[0]]
        pixels = np.flatnonzero(active)
        if not len(pixels):
            continue
        pixels = pixels[np.argsort(delay[pixels])]
        for rows in np.split(pixels, np.flatnonzero(np.diff(delay[pixels]))+1):
            t = delay[rows[0]]
            block = basis[rows].reshape(-1, output.shape[1]).conj().T@field[rows].reshape(-1, len(packet))
            taps[t] = taps.get(t, 0.)+block


def _channel(*, project, source, observation, wavelength_nm, pitch_nm, launch, collect,
             routing, branches=None, discovery=None, vector=False, pixel_delays=False,
             angular_delays=False, mask_slices=None, max_delay_fields=None):
    def basis(modes):
        return _window([0, 0, 0], np.eye(3), pitch_nm, modes)["basis"]

    basis(launch)
    output = basis(collect)
    if np.shape(launch)[1:] != np.shape(collect)[1:]:
        raise ValueError("need common source and observation grid")
    n, m = len(launch), len(collect)
    splitter = _complex(routing, (n+m, m))
    if np.linalg.norm(splitter, 2) > 1+1e-12:
        raise ValueError("active routing")
    base = dict(project=project, source=source, observation=observation, pitch_nm=pitch_nm,
                wavelength_nm=wavelength_nm, vector=vector, pixel_delays=pixel_delays,
                angular_delays=angular_delays, mask_slices=mask_slices)
    if (branches is None) == (discovery is None):
        raise ValueError("choose explicit branches or native discovery")
    result = dict(wavelength_nm=wavelength_nm, taps=[], pitch_nm=pitch_nm)
    if discovery is not None:
        if "mask_slices" in discovery:
            raise ValueError("set mask_slices on channel")
        if "max_delay_fields" in discovery:
            raise ValueError("set max_delay_fields on channel")
        audit = []
        for mode in launch:
            found = space_paths.discover(**base, field_sqrt_W=mode, **discovery)
            branches = found.pop("branches")
            found.pop("field_sqrt_W")
            found.pop("arrivals")
            audit.append(found)
        if not branches:
            raise ValueError("no arrivals, inspect space_paths.discover terminals")
        result.update(discovery=audit, branches=branches)
    for branch in branches:
        columns, paths = [], []
        for mode in launch:
            row = space_paths.solve(**base, branch=branch, field_sqrt_W=mode,
                                    max_delay_fields=max_delay_fields)
            field = _complex(row.pop("field_sqrt_W"), np.shape(mode)[:-1]).ravel()
            overlap = output.conj().T@field
            columns.append(field if pixel_delays else overlap)
            paths.append(dict(row, uncollected_W=row["retained_W"]-float(np.vdot(overlap, overlap).real)))
        fields = np.stack(columns, axis=1)
        if angular_delays:
            reports = result.setdefault("path_reports", [])
            result["taps"].extend(_angular_taps(paths, output, splitter, len(reports)))
            reports.append(paths)
            continue
        if not pixel_delays:
            result["taps"].append(dict(matrix=_pairs(splitter@fields),
                                       delay_s=row["delay_s"], columns=paths))
            continue
        # Group equal detector times before projection. Store column reports once.
        reports = result.setdefault("path_reports", [])
        index = len(reports)
        reports.append(paths)
        times = np.repeat(np.asarray(row["pixel_delay_s"]).ravel(), 2)
        order = np.argsort(times)
        for group in np.split(order, np.flatnonzero(np.diff(times[order]))+1):
            matrix = splitter@(output[group].conj().T@fields[group])
            result["taps"].append(dict(matrix=_pairs(matrix), delay_s=times[group[0]],
                                       path_index=index))
    return result


def bench(*, channels):
    """Compile branches per frequency into parallel causal envelopes."""
    windows, comb = [], []
    for channel in channels:
        windows.extend([dict(modes=channel[k]) for k in ("launch", "collect")])
        comb.append(_channel(**channel))
    result = dict(windows=windows, comb=comb)
    validate(result)
    return result


def echoes(*, bench, max_returns, max_products, loop_delays_s=None):
    """Reinject launch rows a finite number of times in a fixed linear bench."""
    validate(bench)
    if (type(max_returns) is not int or max_returns < 0 or
            type(max_products) is not int or max_products < 1):
        raise ValueError("need nonnegative max_returns and positive max_products")
    count = len(bench["comb"])
    extra = np.zeros(count) if loop_delays_s is None else _real(loop_delays_s, (count,))
    if np.any(extra < 0):
        raise ValueError("negative loop delay")
    result = dict(windows=bench["windows"], comb=[])
    products = 0
    for wait, (channel, _, n, m) in zip(extra, _groups(bench)):
        single = [(tap["delay_s"], _complex(tap["matrix"], (n+m, n)))
                  for tap in channel["taps"]]
        gain = sum(np.linalg.norm(a[:n], 2) for _, a in single)
        read = sum(np.linalg.norm(a[n:], 2) for _, a in single)
        pending = {0.: np.eye(n, dtype=complex)}
        taps = []
        orders = []
        for order in range(max_returns+1):
            if not pending:
                break
            products += len(pending)*len(single)
            if products > max_products:
                raise ValueError("max_products exceeded")
            arrived = {}
            for start, drive in pending.items():
                for delay, matrix in single:
                    t = start+delay
                    arrived[t] = arrived.get(t, 0.)+matrix@drive
            pending = {}
            for t, matrix in sorted(arrived.items()):
                if np.any(matrix[:n]):
                    later = t+wait
                    pending[later] = pending.get(later, 0.)+matrix[:n].copy()
                matrix[:n] = 0.
                taps.append(dict(delay_s=t, matrix=_pairs(matrix), returns=order))
            remaining = sum(np.linalg.norm(a, 2) for a in pending.values())
            orders.append(dict(returns=order, arrival_times=len(arrived),
                               next_times=len(pending), next_norm_sum=remaining))
        # l-infinity in time with Euclidean modal norm. Applies only to
        # repetitions of this fixed, already truncated one-pass operator.
        bound = remaining*read/(1-gain) if gain < 1 else None
        result["comb"].append(dict(wavelength_nm=channel["wavelength_nm"], taps=taps,
                                   single_pass=channel, loop_delay_s=wait,
                                   orders=orders, max_returns=max_returns,
                                   return_norm_sum=gain, omitted_gain_bound=bound))
    validate(result)
    return result


def _groups(bench):
    start = 0
    for j, channel in enumerate(bench["comb"]):
        n, m = (len(w["modes"]) for w in bench["windows"][2*j:2*j+2])
        yield channel, start, n, m
        start += n+m


def validate(bench):
    if (set(bench) != {"comb", "windows"} or not bench["comb"]
            or len(bench["windows"]) != 2*len(bench["comb"])):
        raise ValueError("need two windows for each carrier")
    waves = []
    for channel, start, n, m in _groups(bench):
        wave = float(_real(channel["wavelength_nm"], ()))
        if wave in waves or wave <= 0 or not min(n, m) or not channel["taps"]:
            raise ValueError("need distinct carriers, nonempty modes and taps")
        bound = 0.
        for tap in channel["taps"]:
            if float(_real(tap["delay_s"], ())) <= 0:
                raise ValueError("need positive branch delay")
            bound += np.linalg.norm(_complex(tap["matrix"], (n+m, n)), 2)
        if bound > 1+1e-10:
            raise ValueError("passivity unresolved by sum of branch norms")
        waves.extend([wave]*(n+m))
    return waves


def _sample(times, values, t):
    if t < 0:
        return np.zeros_like(values[0])
    k = np.searchsorted(times, t)
    if k == 0:
        return values[0]
    if k == len(times):
        return values[-1]
    return values[k-1]+(values[k]-values[k-1])*((t-times[k-1])/(times[k]-times[k-1]))


def receive(bench, drive, history, time_s):
    times = [h["time_s"] for h in history]+[time_s]
    emitted = [_complex(h["bench"]["emitted"], drive.shape) for h in history]+[drive]
    out = np.zeros_like(drive)
    returns = []
    for channel, start, n, m in _groups(bench):
        if np.any(drive[start+n:start+n+m]):
            raise ValueError("collect modes cannot drive return paths")
        for tap in channel["taps"]:
            delay = tap["delay_s"]
            amplitude = drive if not time_s else _sample(times, emitted, time_s-delay)
            if time_s == delay:
                amplitude = np.zeros_like(drive)
            contribution = _complex(tap["matrix"], (n+m, n))@amplitude[start:start+n]
            out[start:start+n+m] += contribution
            returns.append(dict(delay_s=delay, wavelength_nm=channel["wavelength_nm"],
                                received=_pairs(contribution)))
    return dict(status="solved", received=_pairs(out), emitted=_pairs(drive), branches=returns)


def _energy(freq, center, slope, t, half):
    # On x in [-1,1] each envelope is center+slope*x. Integrate the
    # Legendre expansion against exp(-i delta_omega half x).
    delta = freq[:, None]-freq
    z = delta*half
    j0, j1, j2 = [spherical_jn(k, abs(z)) for k in range(3)]
    a = center[:, None]*center.conj()
    b = center[:, None]*slope.conj()+slope[:, None]*center.conj()
    c = slope[:, None]*slope.conj()
    return (2*half*np.exp(-1j*delta*t)*(
        (a+c/3)*j0-1j*b*j1*np.sign(z)-2*c*j2/3)).real


def gates(*, bench, history, windows):
    """Project onto one coherent receiving mode per gate with a shared clock."""
    size = len(validate(bench))
    times = _real([h["time_s"] for h in history], (len(history),))
    if not len(times) or times[0] <= 0 or np.any(np.diff(times) <= 0):
        raise ValueError("need increasing transient endpoints")
    emitted = _complex([h["bench"]["emitted"] for h in history], (len(times), size))
    result = []
    for window in windows:
        lo, hi = _real(window["gate_s"], (2,))
        if not 0 <= lo < hi <= times[-1]:
            raise ValueError("gate outside simulated clock")
        rows = window["analyzers"]
        count = len(bench["comb"])
        if len(rows) != count:
            raise ValueError("one receiving analyzer per channel")
        cuts = {lo, hi}
        taps, frequencies = [], []
        for j, (channel, start, n, m) in enumerate(_groups(bench)):
            v = _complex(rows[j], (m,))
            if np.linalg.norm(v) > 1+1e-12:
                raise ValueError("active analyzer")
            frequencies.append(2*np.pi*space_paths.C*1e6/channel["wavelength_nm"])
            for tap in channel["taps"]:
                delay = tap["delay_s"]
                cuts.update(s for s in [delay, *(times+delay)] if lo < s < hi)
                proj = v.conj()@_complex(tap["matrix"], (n+m, n))[n:]
                taps.append((j, delay, emitted[:, start:start+n]@proj))
        cuts = sorted(cuts)
        energy = np.zeros((count, count))
        for a, b in zip(cuts, cuts[1:]):
            endpoints = np.zeros((2, count), complex)
            for j, delay, values in taps:
                if a >= delay:
                    endpoints[:, j] += [_sample(times, values, t-delay) for t in (a, b)]
            energy += _energy(np.asarray(frequencies), endpoints.mean(axis=0),
                              (endpoints[1]-endpoints[0])/2, (a+b)/2, (b-a)/2)
        result.append(dict(gate_s=[lo, hi], energy_J=energy.sum(),
                           carrier_J=np.diag(energy).tolist(), pair_J=energy.tolist(),
                           beat_J=energy.sum()-np.trace(energy), intervals=len(cuts)-1))
    return result


def solve(*, windows, **job):
    result = space_feedback.solve(**job)
    if result["status"] == "converged":
        result["gates"] = gates(bench=job["bench"], history=result["history"], windows=windows)
    return result


if __name__ == "__main__":
    action = bench if sys.argv[1:] == ["--bench"] else solve
    if sys.argv[1:] == ["--echoes"]:
        action = echoes
    print(json.dumps(action(**json.load(sys.stdin)), allow_nan=False))
