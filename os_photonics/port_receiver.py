"""Apply an exported modal circuit to discrete lines. Standalone, standard library only."""
import argparse
from fractions import Fraction
import json
from math import fsum, isfinite
from pathlib import Path
import sys


def _number(x):
    return type(x) in (int, float) and isfinite(x)


def _vector(values, n):
    if (not isinstance(values, list) or len(values) != n
            or any(not isinstance(z, list) or len(z) != 2 or not all(map(_number, z)) for z in values)):
        raise ValueError("supply all complex channels as finite real/imaginary pairs")
    return [complex(*z) for z in values]


def _frequency(s):
    if not isinstance(s, str) or not (f := Fraction(s)) > 0:
        raise ValueError("frequency_Hz must be a positive string")
    return f


def _power(v):
    result = fsum(abs(z)**2 for z in v)
    if not isfinite(result):
        raise ValueError("unresolved power")
    return result


def solve(*, report, source, channels, reference_planes_nm, phase, power_unit, lines):
    """Combine incident amplitudes coherently per line, sum powers across lines."""
    if (not isinstance(source, str) or not source.strip() or not isinstance(lines, list) or not lines
            or not isinstance(channels, list) or not channels
            or not all(isinstance(c, str) and c.strip() for c in channels) or len(set(channels)) != len(channels)
            or not isinstance(reference_planes_nm, list) or len(reference_planes_nm) != len(channels)
            or not all(map(_number, reference_planes_nm))):
        raise ValueError("require a source, ordered channels and planes, and nonempty lines")
    if (report["basis"] != "orthogonal_power_waves" or phase != "exp(-iwt)" or report["phase"] != phase
            or power_unit not in ("W", "W/m") or power_unit != report["power_unit"]):
        raise ValueError("need matched exp(-iwt) orthogonal power-wave basis and units")
    n = len(channels)
    mapping = {}
    for row in report["samples"] + report["uncovered"]:
        f = _frequency(row["frequency_Hz"])
        if f in mapping:
            raise ValueError("duplicate response frequency")
        mapping[f] = row
        if row.get("status") == "solved" and (row["channels"] != channels
                or row["reference_planes_nm"] != reference_planes_nm or row["power_unit"] != power_unit):
            raise ValueError("response channels, reference planes or power units differ")

    records, powers, missing = [], [], []
    seen = set()
    for line in lines:
        f = _frequency(line["frequency_Hz"])
        if f in seen:
            raise ValueError("combine coherent amplitudes before supplying each frequency")
        seen.add(f)
        a = _vector(line["incident"], n)
        incident = _power(a)
        if not incident:
            raise ValueError("require positive power per line")
        rec = dict(frequency_Hz=str(f), incident_power=incident)
        row = mapping.get(f)
        if row is None or row.get("status") != "solved":
            reason = "not_sampled" if row is None else row.get("status", "uncovered")
            rec.update(status=reason, outgoing=None, outgoing_power=None, evidence=row)
            missing.append(incident)
        else:
            s = row["S"]
            if not isinstance(s, list) or len(s) != n:
                raise ValueError("need a square scattering matrix")
            b = [sum(z*v for z, v in zip(_vector(r, n), a)) for r in s]
            by_channel = [_power([v]) for v in b]
            powers.append(by_channel)
            rec.update(status="computed", outgoing=[[v.real, v.imag] for v in b],
                       outgoing_power=by_channel, passive=row["passive"])
        records.append(rec)

    total = fsum(r["incident_power"] for r in records)
    subtotal = [fsum(col) for col in zip(*powers)] if powers else None
    return dict(status="uncovered" if not powers else "partial" if missing else "computed",
                source=source, channels=channels, reference_planes_nm=reference_planes_nm,
                power_unit=power_unit, phase=phase, lines=records, incident_power=total,
                uncovered_incident_power=fsum(missing), covered_output_power=subtotal,
                output_power=None if missing else subtotal)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path, nargs="?", help="circuit report in place of inline report")
    args = parser.parse_args()
    try:
        request = json.load(sys.stdin)
        if args.report:
            if "report" in request:
                raise ValueError("supply report only once")
            request["report"] = json.loads(args.report.read_text(encoding="utf8"))
        print(json.dumps(solve(**request), allow_nan=False))
    except (OSError, ValueError, ZeroDivisionError, OverflowError, KeyError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
