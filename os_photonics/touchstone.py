"""Offline optical modal S-parameter import and exact-frequency circuit assembly."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
import hashlib
import json
from math import cos, sin, radians, isfinite
from pathlib import Path
import re
import sys

from . import solve as kernel
from .slab_path import solve as slab_path
from .vector_path import solve as vector_path
from .fiber_path import solve as fiber_path

_UNITS = {"HZ": 1, "KHZ": 10**3, "MHZ": 10**6, "GHZ": 10**9}
_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


class Unsupported(ValueError):
    """A file or declared port basis outside the supported subset."""


def _number(token, line):
    if not _NUMBER.fullmatch(token) or not isfinite(float(token)):
        raise ValueError(f"line {line}: expected a finite decimal number")
    return float(token)


def _pair(a, b, fmt, direction, line):
    if fmt == "RI":
        return [a, direction*b]
    if fmt == "DB":
        try:
            a = 10**(a/20)
        except OverflowError as exc:
            raise ValueError(f"line {line}: dB magnitude overflow") from exc
        if a == 0:
            raise ValueError(f"line {line}: dB magnitude underflow")
    if a < 0:
        raise ValueError(f"line {line}: negative magnitude")
    phase = radians(b)
    return [a*cos(phase), direction*a*sin(phase)]


def read_s2p(*, channels, **kwargs):
    """Read explicit Touchstone 1.x S, one complete two-port row per frequency."""
    if not isinstance(channels, list) or len(channels) != 2:
        raise ValueError("read_s2p requires exactly two channels")
    return read_snp(channels=channels, **kwargs)


def read_snp(*, text, channels, reference_planes_nm, source, kind, phase, basis, power_unit="W/m"):
    """Read complete modal matrices with N determined by the caller's labels."""
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured", "simulated", "fitted", "calculated")
            or not isinstance(channels, list) or not 1 <= len(channels) <= 32
            or not all(isinstance(k, str) and k.strip() for k in channels) or len(set(channels)) != len(channels)
            or not isinstance(reference_planes_nm, list) or len(reference_planes_nm) != len(channels)
            or not all(type(x) in (int, float) and isfinite(x) for x in reference_planes_nm)):
        raise ValueError("require source, kind, 1..32 distinct channel labels and corresponding reference planes in nm")
    if phase not in ("exp(+iwt)", "exp(-iwt)") or basis != "orthogonal_power_waves":
        raise Unsupported("require explicit exp(+iwt) or exp(-iwt) and orthogonal_power_waves")
    if power_unit not in ("W", "W/m"):
        raise Unsupported("use W for 3D modal power or W/m for a slab")
    raw = text.encode("utf8") if isinstance(text, str) else text
    if not isinstance(raw, bytes):
        raise ValueError("expected Touchstone text or bytes")
    direction = -1 if phase == "exp(+iwt)" else 1
    n = len(channels)
    entries = []
    rows = []
    fmt = None
    for line, raw_line in enumerate(raw.decode("utf-8-sig").splitlines(), 1):
        data = raw_line.partition("!")[0].strip()
        if not data:
            continue
        if data.startswith("["):
            raise Unsupported(f"line {line}: Touchstone keyword blocks unsupported")
        if data.startswith("#"):
            opt = data[1:].upper().split()
            if (fmt or len(opt) != 5 or opt[0] not in _UNITS or opt[1] != "S"
                    or opt[2] not in ("RI", "MA", "DB") or opt[3] != "R"):
                raise Unsupported(f"line {line}: need a single explicit # unit S RI|MA|DB R ohms")
            unit, _, fmt, _, impedance = opt
            if _number(impedance, line) <= 0:
                raise ValueError(f"line {line}: positive real reference resistance required")
            continue
        if not fmt:
            raise Unsupported(f"line {line}: missing option line")
        fields = data.split()
        if not entries:
            start = line
            token = fields.pop(0)
            f = _number(token, line)
            if f <= 0 or not isfinite(f*_UNITS[unit]):
                raise ValueError(f"line {line}: expected positive finite frequency")
            hz = Fraction(token)*_UNITS[unit]
            wavelength = float(299792458000000000/hz)
            if not isfinite(wavelength) or wavelength <= 0 or (rows and wavelength >= rows[-1]["wavelength_nm"]):
                raise ValueError(f"line {line}: frequencies must increase and resolve distinct wavelengths")
        # Two ports have the special column order. For N >= 3 each row starts
        # a separate line, with up to four pairs before continuation.
        pairs = 4 if n == 2 else min(4, n - len(entries) % n)
        if len(fields) != 2*pairs:
            raise Unsupported(f"line {line}: expected {pairs} S pairs for {n} channels")
        values = [_number(t, line) for t in fields]
        entries.extend(_pair(a, b, fmt, direction, line) for a, b in zip(values[::2], values[1::2]))
        if len(entries) == n*n:
            if n == 2:
                entries[1], entries[2] = entries[2], entries[1]
            rows.append(dict(line=start, frequency_Hz=str(hz), wavelength_nm=wavelength,
                             S=[entries[i:i+n] for i in range(0, n*n, n)]))
            entries = []
    if entries:
        raise ValueError(f"line {start}: incomplete {n}-port matrix")
    if not rows:
        raise ValueError("no network data")
    return dict(source=source, kind=kind, sha256=hashlib.sha256(raw).hexdigest(),
                channels=channels, reference_planes_nm=reference_planes_nm, basis=basis,
                input_phase=phase, phase="exp(-iwt)", reference_ohm=str(Fraction(impedance)),
                input_format=fmt, input_unit=unit, power_unit=power_unit, samples=rows[::-1])


def _hz(token):
    if not isinstance(token, str) or not _NUMBER.fullmatch(token) or _number(token, "Hz") <= 0:
        raise ValueError("frequency_Hz must be a positive decimal string")
    return str(Fraction(token))


def _track(table, *, reference, error_source, samples, min_overlap=0.8):
    """Map dimensionless S into a fixed channel order by reciprocal field alignment."""
    if table["power_unit"] != "W":
        raise Unsupported("porttrack needs a 3D unit-watt modal basis")
    targets = {}
    for sample in samples:
        hz = _hz(sample["frequency_Hz"])
        if hz in targets or set(sample) != {"frequency_Hz", "source", "port_ids", "modes"}:
            raise ValueError("provide one source, port_ids and modes per field frequency")
        targets[hz] = sample
    requests = []
    for row in table["samples"]:
        sample = targets.get(row["frequency_Hz"])
        if sample is None:
            continue
        target = dict(channels=table["channels"], reference_planes_nm=table["reference_planes_nm"],
                      wavelength_nm=row["wavelength_nm"], S=row["S"], spacing_nm=reference["spacing_nm"],
                      source=sample["source"], port_ids=sample["port_ids"], modes=sample["modes"])
        requests.append(dict(task="porttrack", reference=reference, target=target,
                             error_source=error_source, min_overlap=min_overlap))
    if not requests:
        raise ValueError("no fields coincide with imported frequencies")
    records = iter(kernel(requests))
    rows = []
    for row in table["samples"]:
        data = dict(row, raw_S=row["S"], S=None, status="missing_fields")
        if row["frequency_Hz"] in targets:
            match = next(records)["result"]
            data.update(S=match["S"], status=match["status"], alignment=match)
        rows.append(data)
    return dict(table, raw_channels=table["channels"], raw_reference_planes_nm=table["reference_planes_nm"],
                raw_kind=table["kind"], channels=reference["channels"], kind="calculated",
                reference_planes_nm=reference["reference_planes_nm"], samples=rows)


def _deembed(table, *, outward_sign, absolute_error, fixtures=None, coupled_fixture=None):
    """Apply frequency-matched reflecting fixture calibration before assembly."""
    if (fixtures is None) == (coupled_fixture is None):
        raise ValueError("choose individual fixtures or one coupled_fixture")
    n = len(table["channels"])
    joint = coupled_fixture is not None
    files = [coupled_fixture] if joint else fixtures
    if not isinstance(files, list) or len(files) != (1 if joint else n):
        raise ValueError("require one two-port per device channel or a joint fixture")
    if not isinstance(outward_sign, list) or len(outward_sign) != n or any(
            type(x) not in (int, float) or x not in (-1, 1) for x in outward_sign):
        raise ValueError("require an outward sign per instrument channel")
    for e in [absolute_error, *(item["absolute_error"] for item in files)]:
        if type(e) not in (float, int) or not isfinite(e) or e < 0:
            raise ValueError("require nonnegative absolute_error on each file")
    channels, planes, probes, provenance = [], [], [], []
    width = n if joint else 1
    for j, item in enumerate(files):
        f = read_snp(**{k: v for k, v in item.items() if k != "absolute_error"})
        if (len(f["channels"]) != 2*width or f["channels"][:width] != table["channels"][j:j+width]
                or f["reference_planes_nm"][:width] != table["reference_planes_nm"][j:j+width]
                or f["reference_ohm"] != table["reference_ohm"] or f["power_unit"] != table["power_unit"]):
            raise ValueError("require instrument-first fixture channels with matching planes, units and reference")
        channels.extend(f["channels"][width:])
        planes.extend(f["reference_planes_nm"][width:])
        probe = {}
        for r in f.pop("samples"):
            probe[r["frequency_Hz"]] = dict(source=f["source"], absolute_error=item["absolute_error"],
                reference_planes_nm=f["reference_planes_nm"], wavelength_nm=r["wavelength_nm"],
                channels=f["channels"], channel=f["channels"][0], S=r["S"])
        probes.append(probe)
        provenance.append(dict(f, absolute_error=item["absolute_error"]))
    if len(set(channels)) != n:
        raise ValueError("duplicate device channel")
    requests, rows = [], []
    for row in table["samples"]:
        hz = row["frequency_Hz"]
        missing = [j for j, probe in enumerate(probes) if hz not in probe]
        data = dict(row, input_S=row["S"], S=None, missing_fixture_indices=missing)
        rows.append(data)
        if missing:
            data["status"] = "missing_fixture"
            continue
        calibration = dict(coupled_fixture=probes[0][hz]) if joint else dict(fixtures=[p[hz] for p in probes])
        requests.append(dict(task="portdata", source=table["source"], kind=table["kind"],
                             channels=table["channels"], reference_planes_nm=table["reference_planes_nm"],
                             propagation_source=", ".join(f["source"] for f in provenance),
                             wavelength_nm=row["wavelength_nm"], S=row["S"], absolute_error=absolute_error,
                             outward_sign=outward_sign, target_planes_nm=planes, **calibration))
    records = iter(kernel(requests) if requests else [])
    for row in rows:
        if row["missing_fixture_indices"]:
            continue
        result = next(records)["result"]
        row.update(deembedding=result, S=result["S"],
                   status="solved" if result["status"] == "solved" else "unresolved_fixture")
    return dict(table, raw_channels=table["channels"], raw_reference_planes_nm=table["reference_planes_nm"],
                raw_kind=table["kind"], kind="calculated", channels=channels, reference_planes_nm=planes,
                calibration=provenance, samples=rows)


def _component(*, shift=None, tracking=None, deembed=None, **component):
    table = read_snp(**component)
    if deembed is not None:
        if tracking is not None or shift is not None:
            raise Unsupported("supply fixture calibration separately from tracking or matched shift")
        return _deembed(table, **deembed)
    if tracking is not None:
        table = _track(table, **tracking)
    if shift is None:
        return table
    common = {"propagation_source", "target_planes_nm", "outward_sign", "tolerance"}
    params = {"beta_rad_m", "alpha_power_m_inv", "beta_error_rad_m", "alpha_error_power_m_inv",
              "extension_error_nm", "absolute_error"}
    if not isinstance(shift, dict) or set(shift) - common - params - {"samples"}:
        raise Unsupported("use matched portdata shift parameters only")
    req = {k: v for k, v in shift.items() if k != "samples"}
    by_hz = {}
    if "samples" in shift:
        if "beta_rad_m" in req:
            raise ValueError("provide shared beta_rad_m or per-frequency beta_rad_m")
        for r in shift["samples"]:
            if "beta_rad_m" not in r or "frequency_Hz" not in r or set(r) - params - {"frequency_Hz"}:
                raise ValueError("shift samples need frequency_Hz, beta_rad_m and optional path data")
            hz = _hz(r["frequency_Hz"])
            if hz in by_hz:
                raise ValueError("duplicate shift frequency")
            by_hz[hz] = {k: v for k, v in r.items() if k != "frequency_Hz"}
    rows = []
    for row in table["samples"]:
        hz = row["frequency_Hz"]
        if row["S"] is not None and ("samples" not in shift or hz in by_hz):
            rows.append(dict(row, **by_hz.get(hz, {})))
    if not rows:
        raise ValueError("no shift samples coincide with imported frequencies")
    moved = kernel(dict(task="portdata", channels=table["channels"], source=table["source"],
                        reference_planes_nm=table["reference_planes_nm"], kind=table["kind"],
                        samples=rows, **req))["result"]
    results = iter(moved.pop("samples"))
    samples = []
    for row in table["samples"]:
        data = dict(row, input_S=row["S"])
        if row["S"] is None:
            samples.append(data)
            continue
        if "samples" in shift and row["frequency_Hz"] not in by_hz:
            data.update(status="missing_propagation", S=None)
        else:
            data.update(next(results), status="solved")
        samples.append(data)
    return dict(table, samples=samples, reference_planes_nm=moved["reference_planes_nm"],
                kind="calculated", shift=shift, transformation=moved)


def _decimal(ratio):
    # Exact terminating decimal for a reduced rational from a decimal input.
    q = Fraction(ratio)
    with localcontext() as ctx:
        ctx.prec = len(str(q.numerator)) + q.denominator.bit_length()
        return format(Decimal(q.numerator) / Decimal(q.denominator), "f")


def export_s2p(report, *, phase="exp(-iwt)"):
    """Export only a two-port response."""
    component = export_snp(report, phase=phase)
    if len(component["channels"]) != 2:
        raise ValueError("need a solved two-port response")
    return component


def export_snp(report, *, phase="exp(-iwt)"):
    """Return a reusable component with only available samples, plus inline Touchstone text."""
    if phase not in ("exp(-iwt)", "exp(+iwt)"):
        raise ValueError("choose exp(-iwt) or exp(+iwt)")
    tables = report["tables"]
    if report["status"] == "imported":
        if len(tables) != 1:
            raise ValueError("export a single component or a connected circuit")
        model = tables[0]
        samples = [r for r in model["samples"] if r["S"] is not None]
    else:
        samples = [r for r in report["samples"] if r["status"] == "solved"]
        model = samples[0] if samples else {}
    if not samples:
        raise ValueError("need at least one solved response")
    lines = [f"! OS Photonics {phase}, orthogonal power waves, sampled frequencies only",
             "# Hz S RI R " + _decimal(tables[0]["reference_ohm"])]
    for row in reversed(samples):
        s = row["S"]
        lines_at_hz = [[s[0][0], s[1][0], s[0][1], s[1][1]]] if len(s) == 2 else s
        prefix = [_decimal(row["frequency_Hz"])]
        for matrix_row in lines_at_hz:
            for j in range(0, len(matrix_row), 4):
                fields = prefix.copy()
                for x, y in matrix_row[j:j+4]:
                    fields.extend((str(x), str(y if phase == "exp(-iwt)" else -y)))
                lines.append(" ".join(fields))
                prefix = []
    return dict(text="\n".join(lines)+"\n", source="OS Photonics export of " +
                ", ".join(t["source"] for t in tables), kind="calculated", phase=phase,
                channels=model["channels"], reference_planes_nm=model["reference_planes_nm"],
                basis="orthogonal_power_waves", power_unit=tables[0]["power_unit"])


def solve(*, components, links=None, incident=None, frequencies_Hz=None):
    """Import named devices, optionally connect their matched mode channels."""
    if not components:
        raise ValueError("require at least one component")
    tables = [_component(**c) for c in components]
    labels = [k for t in tables for k in t["channels"]]
    if len(labels) != len(set(labels)):
        raise ValueError("channel labels must be globally distinct")
    if links is None:
        if incident is not None or frequencies_Hz is not None:
            raise ValueError("incident and frequencies_Hz require a circuit")
        return dict(status="imported", tables=tables)
    if not links:
        raise ValueError("provide connections or omit links for import only")
    if len({t["reference_ohm"] for t in tables}) != 1:
        raise Unsupported("different reference resistances require explicit renormalization")
    if any(set(link) not in ({"channels", "through", "source"}, {"channels", "slab", "source"},
                              {"channels", "vector", "source"}, {"channels", "fiber", "source"})
           for link in links):
        raise Unsupported("supply channels, source and through, slab, fiber or vector per connection")
    unit = tables[0]["power_unit"]
    if any(t["power_unit"] != unit for t in tables) or (unit == "W" and any("slab" in link for link in links)):
        raise Unsupported("use one common power unit and W/m for slab links")
    if unit != "W" and any("vector" in link or "fiber" in link for link in links):
        raise Unsupported("fiber and vector paths require a unit-watt basis")
    by_hz = [{r["frequency_Hz"]: r for r in t["samples"]} for t in tables]
    requests, missing, frequencies = [], [], []
    grid = set().union(*by_hz)
    if frequencies_Hz is not None:
        grid = {_hz(f) for f in frequencies_Hz}
        if not isinstance(frequencies_Hz, list) or not grid or len(grid) != len(frequencies_Hz):
            raise ValueError("require a nonempty list of distinct frequencies_Hz")
    for hz in sorted(grid, key=Fraction, reverse=True):
        absent = [t["channels"] for t, rows in zip(tables, by_hz) if hz not in rows]
        unavailable = [t["channels"] for t, rows in zip(tables, by_hz)
                       if hz in rows and rows[hz].get("status") == "missing_propagation"]
        untracked = [dict(channels=t["channels"], reason=rows[hz]["status"])
                     for t, rows in zip(tables, by_hz)
                     if hz in rows and rows[hz].get("status") in ("missing_fields", "unresolved")]
        uncalibrated = [dict(channels=t["channels"], reason=rows[hz]["status"])
                        for t, rows in zip(tables, by_hz)
                        if hz in rows and rows[hz].get("status") in ("missing_fixture", "unresolved_fixture")]
        if absent or unavailable or untracked or uncalibrated:
            gap = dict(frequency_Hz=hz, missing_channels=absent)
            if unavailable:
                gap["missing_propagation"] = unavailable
            if untracked:
                gap["untracked"] = untracked
            if uncalibrated:
                gap["uncalibrated"] = uncalibrated
            missing.append(gap)
            continue
        blocks = [dict(source=t["source"], channels=t["channels"],
                       reference_planes_nm=t["reference_planes_nm"], S=rows[hz]["S"])
                  for t, rows in zip(tables, by_hz)]
        req = dict(task="circuit", components=blocks, links=list(links), wavelength_nm=by_hz[0][hz]["wavelength_nm"])
        if incident is not None:
            req["incident"] = incident
        requests.append(req)
        frequencies.append(hz)
    paths = []
    missing_modes = [[] for req in requests]
    for j, link in enumerate(links):
        if "through" in link or not requests:
            continue
        solvers = {"slab": slab_path, "vector": vector_path, "fiber": fiber_path}
        key = next(k for k in solvers if k in link)
        solver = solvers[key]
        path = solver(wavelengths_nm=[req["wavelength_nm"] for req in requests], **link[key])
        paths.append(dict(link_index=j, source=link["source"], channels=link["channels"], **path))
        for i, row in enumerate(path["samples"]):
            if row["through"] is None:
                missing_modes[i].append(dict(link_index=j, reason=row["status"]))
            else:
                requests[i]["links"][j] = dict(channels=link["channels"], source=link["source"],
                                               through=row["through"])
    valid = [req for req, errors in zip(requests, missing_modes) if not errors]
    records = iter(kernel(valid) if valid else [])
    samples = []
    for hz, req, errors in zip(frequencies, requests, missing_modes):
        if errors:
            row = dict(status="unavailable_mode", wavelength_nm=req["wavelength_nm"], S=None,
                       missing_modes=errors)
        else:
            row = next(records)["result"]
            if unit == "W" and row["status"] == "solved":
                # The matched circuit operates on dimensionless S and through
                # factors. Squared amplitudes inherit the common drive unit.
                for item in [row, *row["internal"]]:
                    for key in list(item):
                        if key.endswith("_W_m"):
                            item[key[:-2]] = item.pop(key)
        samples.append(dict(frequency_Hz=hz, power_unit=unit, **row))
    solved = sum(r["status"] == "solved" for r in samples)
    status = ("uncovered" if not samples else "unresolved" if not solved else
              "partial" if missing or solved < len(samples) else "solved")
    return dict(status=status, tables=tables, samples=samples, uncovered=missing, solved=solved, paths=paths,
                phase="exp(-iwt)", basis="orthogonal_power_waves", power_unit=unit)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path, help="one .sNp per component, replacing omitted text")
    parser.add_argument("--export", type=Path, help="write available response to a new .sNp")
    parser.add_argument("--phase", choices=("exp(+iwt)", "exp(-iwt)"), default="exp(-iwt)",
                        help="export phase convention")
    args = parser.parse_args()
    try:
        request = json.load(sys.stdin)
        if args.files:
            components = request["components"]
            if len(args.files) != len(components) or any("text" in c for c in components):
                raise ValueError("provide one file per component and omit inline text")
            for component, path in zip(components, args.files):
                component["text"] = path.read_bytes()
        report = solve(**request)
        if args.export:
            exported = export_snp(report, phase=args.phase)
            suffix = f".s{len(exported['channels'])}p"
            if args.export.suffix.lower() != suffix:
                raise ValueError(f"expected export suffix {suffix}")
            with args.export.open("x", encoding="ascii") as output:
                output.write(exported.pop("text"))
            report["export"] = exported
        print(json.dumps(report, allow_nan=False))
    except (ValueError, OSError, KeyError, TypeError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
