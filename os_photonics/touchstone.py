"""Offline optical modal S2P import and exact-frequency circuit assembly."""
import argparse
from fractions import Fraction
import hashlib
import json
from math import cos, sin, radians, isfinite
from pathlib import Path
import re
import sys

from . import solve as kernel
from .slab_path import solve as slab_path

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


def read_s2p(*, text, channels, reference_planes_nm, source, kind, phase, basis):
    """Read explicit Touchstone 1.x S, one complete two-port row per frequency."""
    if (not isinstance(source, str) or not source.strip() or kind not in ("synthetic", "measured", "simulated", "fitted")
            or not isinstance(channels, list) or len(channels) != 2
            or not all(isinstance(k, str) and k.strip() for k in channels) or channels[0] == channels[1]
            or not isinstance(reference_planes_nm, list) or len(reference_planes_nm) != 2
            or not all(type(x) in (int, float) and isfinite(x) for x in reference_planes_nm)):
        raise ValueError("require source, kind, two channel labels and both reference planes in nm")
    if phase not in ("exp(+iwt)", "exp(-iwt)") or basis != "orthogonal_power_waves":
        raise Unsupported("require explicit exp(+iwt) or exp(-iwt) and orthogonal_power_waves")
    raw = text.encode("utf8") if isinstance(text, str) else text
    if not isinstance(raw, bytes):
        raise ValueError("expected S2P text or bytes")
    direction = -1 if phase == "exp(+iwt)" else 1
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
        if len(fields) != 9:
            raise Unsupported(f"line {line}: require frequency and four S pairs, no noise block")
        f, *values = [_number(t, line) for t in fields]
        if f <= 0 or not isfinite(f*_UNITS[unit]):
            raise ValueError(f"line {line}: expected positive finite frequency")
        hz = Fraction(fields[0])*_UNITS[unit]
        wavelength = float(299792458000000000/hz)
        if not isfinite(wavelength) or wavelength <= 0 or (rows and wavelength >= rows[-1]["wavelength_nm"]):
            raise ValueError(f"line {line}: frequencies must increase and resolve distinct wavelengths")
        s11, s21, s12, s22 = [_pair(a, b, fmt, direction, line)
                              for a, b in zip(values[::2], values[1::2])]
        rows.append(dict(line=line, frequency_Hz=str(hz), wavelength_nm=wavelength,
                         S=[[s11, s12], [s21, s22]]))
    if not rows:
        raise ValueError("no network data")
    return dict(source=source, kind=kind, sha256=hashlib.sha256(raw).hexdigest(),
                channels=channels, reference_planes_nm=reference_planes_nm, basis=basis,
                input_phase=phase, phase="exp(-iwt)", reference_ohm=str(Fraction(impedance)),
                input_format=fmt, input_unit=unit, samples=rows[::-1])


def solve(*, components, links=None, incident=None):
    """Import named devices, optionally connect their matched mode channels."""
    if not components:
        raise ValueError("require at least one component")
    tables = [read_s2p(**c) for c in components]
    labels = [k for t in tables for k in t["channels"]]
    if len(labels) != len(set(labels)):
        raise ValueError("channel labels must be globally distinct")
    if links is None:
        if incident is not None:
            raise ValueError("incident requires a circuit")
        return dict(status="imported", tables=tables)
    if not links:
        raise ValueError("provide connections or omit links for import only")
    if len({t["reference_ohm"] for t in tables}) != 1:
        raise Unsupported("different reference resistances require explicit renormalization")
    if any(set(link) not in ({"channels", "through", "source"}, {"channels", "slab", "source"})
           for link in links):
        raise Unsupported("supply channels, source and either through or slab per connection")
    by_hz = [{r["frequency_Hz"]: r for r in t["samples"]} for t in tables]
    requests, missing, frequencies = [], [], []
    for hz in sorted(set().union(*by_hz), key=Fraction, reverse=True):
        absent = [t["channels"] for t, rows in zip(tables, by_hz) if hz not in rows]
        if absent:
            missing.append(dict(frequency_Hz=hz, missing_channels=absent))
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
        if "slab" not in link or not requests:
            continue
        path = slab_path(wavelengths_nm=[req["wavelength_nm"] for req in requests], **link["slab"])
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
        samples.append(dict(frequency_Hz=hz, **row))
    solved = sum(r["status"] == "solved" for r in samples)
    status = ("uncovered" if not samples else "unresolved" if not solved else
              "partial" if missing or solved < len(samples) else "solved")
    return dict(status=status, tables=tables, samples=samples, uncovered=missing, solved=solved, paths=paths)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path, help="one .s2p per component, replacing omitted text")
    args = parser.parse_args()
    try:
        request = json.load(sys.stdin)
        if args.files:
            components = request["components"]
            if len(args.files) != len(components) or any("text" in c for c in components):
                raise ValueError("provide one file per component and omit inline text")
            for component, path in zip(components, args.files):
                component["text"] = path.read_bytes()
        print(json.dumps(solve(**request), allow_nan=False))
    except (ValueError, OSError, KeyError, TypeError, OverflowError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
