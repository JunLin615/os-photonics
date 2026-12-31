"""Convert full-rank modal coordinates to standalone orthogonal power waves."""
import json
import sys

from .port_receiver import _frequency, _number, _vector

try:
    import numpy as np
except ImportError:
    np = None


def _pairs(a):
    return np.stack((a.real, a.imag), axis=-1).tolist()


def _matrix(rows, n):
    if not isinstance(rows, list) or len(rows) != n:
        raise ValueError("require a square complex matrix")
    return np.asarray([_vector(r, n) for r in rows])


def _factor(rows, planes):
    """Ordered power coordinates w = R c, G = R* R with positive diagonal."""
    g = _matrix(rows, len(planes))
    if any(g[i, j] and a != b for i, a in enumerate(planes) for j, b in enumerate(planes)):
        raise ValueError("no power overlap between distinct planes")
    scale = np.max(abs(g))
    if not np.max(abs(g - g.conj().T)) <= 1e-12 * scale:
        raise ValueError("require Hermitian power metrics")
    try:
        r = np.linalg.cholesky((g + g.conj().T) / 2).conj().T
    except np.linalg.LinAlgError as exc:
        raise ValueError("require positive definite power metrics") from exc
    return r, float(np.linalg.cond(r))


def solve(*, source, channels, reference_planes_nm, phase, power_unit, samples,
          max_condition, gain_tolerance):
    """Import coefficient scattering matrices with independent input/output Grams."""
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    if (not isinstance(source, str) or not source.strip() or not isinstance(channels, list)
            or not channels or not all(isinstance(c, str) and c.strip() for c in channels)
            or len(set(channels)) != len(channels) or not isinstance(reference_planes_nm, list)
            or len(reference_planes_nm) != len(channels) or not all(map(_number, reference_planes_nm))
            or phase != "exp(-iwt)" or power_unit not in ("W", "W/m")
            or not isinstance(samples, list) or not samples
            or not _number(max_condition) or max_condition < 1
            or not _number(gain_tolerance) or gain_tolerance < 0):
        raise ValueError("require sourced channels, planes, phase, units, samples and limits")
    names = ["power:" + c for c in channels]
    result = []
    seen = set()
    solved = 0
    for sample in samples:
        if set(sample) != {"frequency_Hz", "incident_gram", "outgoing_gram", "S"}:
            raise ValueError("supply frequency_Hz, incident_gram, outgoing_gram and S")
        f = _frequency(sample["frequency_Hz"])
        if f in seen:
            raise ValueError("duplicate frequency")
        seen.add(f)
        row = dict(frequency_Hz=str(f), native=sample, channels=names,
                   reference_planes_nm=reference_planes_nm, power_unit=power_unit, S=None)
        result.append(row)
        s = _matrix(sample["S"], len(channels))
        a, ca = _factor(sample["incident_gram"], reference_planes_nm)
        b, cb = _factor(sample["outgoing_gram"], reference_planes_nm)
        row.update(incident_condition=ca, outgoing_condition=cb)
        if max(ca, cb) > max_condition:
            row.update(status="ill_conditioned")
            continue
        # S maps coordinates, unlike a quadratic loss form.
        normalized = np.linalg.solve(a.T, (b @ s).T).T
        gain = float(np.linalg.norm(normalized, 2)) ** 2
        row.update(status="solved", S=_pairs(normalized), max_power_gain=gain,
                   passive=gain <= 1 + gain_tolerance,
                   incident_to_power=_pairs(a), outgoing_to_power=_pairs(b))
        solved += 1
    return dict(status="solved" if solved == len(samples) else "partial" if solved else "unresolved",
                solved=solved, source=source, native_channels=channels, channels=names,
                reference_planes_nm=reference_planes_nm, samples=result, uncovered=[],
                basis="orthogonal_power_waves", phase=phase, power_unit=power_unit,
                max_condition=max_condition, gain_tolerance=gain_tolerance)


def apply(*, report, lines):
    """Drive exact sampled frequencies in native coefficients, retaining interference."""
    from .port_receiver import solve as receive
    if np is None:
        return dict(status="missing_dependency", package="numpy")
    n = len(report["channels"])
    rows = {_frequency(r["frequency_Hz"]): r for r in report["samples"]}
    drives = []
    for line in lines:
        row = rows.get(_frequency(line["frequency_Hz"]))
        if row is None or row["status"] != "solved":
            raise ValueError("native drive needs resolved power coordinates at every frequency")
        a = _matrix(row["incident_to_power"], n) @ _vector(line["incident"], n)
        drives.append(dict(frequency_Hz=row["frequency_Hz"], incident=_pairs(a)))
    output = receive(report=report, lines=drives, **{k: report[k] for k in
                     ("source", "channels", "reference_planes_nm", "phase", "power_unit")})
    for line, native in zip(output["lines"], lines):
        row = rows[_frequency(line["frequency_Hz"])]
        b = np.linalg.solve(_matrix(row["outgoing_to_power"], n), _vector(line["outgoing"], n))
        line.update(native_outgoing=_pairs(b), native_incident=native["incident"])
    return dict(output, native_channels=report["native_channels"])


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
