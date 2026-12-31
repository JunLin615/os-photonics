"""Independent spectral lines driving one matched fiber, with explicit gaps."""
from fractions import Fraction
import json
from math import fsum
import sys

from .fiber_trace import solve as trace
from .touchstone import _hz


def solve(*, source, parameters, lines, reference_ohm, start_nm=0, points_nm=None, distances_nm=None):
    """Sum powers on a fixed modal basis, retaining separate complex fields."""
    if (not isinstance(lines, list) or not lines
            or any(not isinstance(line, dict) or set(line) != {"frequency_Hz","left","right"} for line in lines)):
        raise ValueError("supply nonempty lines with frequency_Hz, left and right")
    frequencies = [_hz(line["frequency_Hz"]) for line in lines]
    if len(set(frequencies)) != len(lines):
        raise ValueError("combine coherent fields at each frequency before projecting")
    rows = []
    missing = []
    outputs = []
    known = []
    for line in lines:
        result = trace(source=source, parameters=parameters, reference_ohm=reference_ohm,
                       start_nm=start_nm, points_nm=points_nm, distances_nm=distances_nm, **line)
        port = result["report"]["samples"][0]
        if result["status"] == "unavailable_mode":
            missing.append(line["frequency_Hz"])
        elif result["status"] == "zero_projection":
            outputs.append([0]*len(port["channels"]))
        else:
            outputs.append(result["receiver"]["output_power"])
        if result["status"] != "unavailable_mode":
            known.append(result)
        rows.append(dict(frequency_Hz=line["frequency_Hz"], **result))
    frames = [row.get("aperture", {}).get("fiber_frame") for row in known]
    if any(frames) and any(frame != frames[0] for frame in frames):
        raise ValueError("all resolved lines need the same registered fiber frame")
    # Touchstone emits the reverse of report order. Keep per-mode path evidence aligned.
    ordered = sorted(rows, key=lambda r: Fraction(r["frequency_Hz"]), reverse=True)
    samples = [r["report"]["samples"][0] for r in ordered]
    if len({r["wavelength_nm"] for r in samples}) != len(samples):
        raise ValueError("frequencies do not resolve distinct wavelengths")
    paths = []
    for group in zip(*(r["report"]["paths"] for r in ordered)):
        modes = [p["samples"][0] for p in group]
        n = sum(m["through"] is not None for m in modes)
        paths.append(dict(group[0], samples=modes,
                          status="solved" if n == len(rows) else "partial" if n else "unavailable"))
    status = "partial" if known and missing else "unresolved" if missing else "solved"
    report = dict(rows[0]["report"], samples=samples, paths=paths, solved=len(known), status=status)
    subtotal = [fsum(column) for column in zip(*outputs)] if known else None
    flux = None
    if known and points_nm is not None:
        flux = [dict(distance_nm=d, flux_z_W_m2=[
            fsum(r["planes"][i]["samples"][j]["flux_z_W_m2"] for r in known)
            for j in range(len(points_nm))]) for i,d in enumerate(distances_nm)]
    return dict(status=status, report=report, lines=rows, missing_Hz=missing, channels=samples[0]["channels"],
                covered_output_W=subtotal, output_W=None if missing else subtotal,
                points_nm=points_nm, covered_planes=flux, planes=None if missing else flux)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
