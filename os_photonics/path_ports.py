"""Portable matched modal ports without fixture components."""
from fractions import Fraction
import json
from math import isfinite, pi
import sys

from .open_path import solve as open_path
from .touchstone import _hz, fiber_path, slab_path, vector_path


def solve(*, source, channels, frequencies_Hz, model, parameters, reference_ohm, start_nm=0):
    """Build a sampled report for port_receiver and Touchstone export."""
    solvers = {"open": open_path, "fiber": fiber_path, "slab": slab_path, "vector": vector_path}
    if model not in solvers or not isinstance(parameters, dict) or "wavelengths_nm" in parameters:
        raise ValueError("choose open, fiber, slab or vector with path parameters excluding wavelengths")
    branches = [parameters]
    if model == "fiber" and "modes" in parameters:
        shared = parameters.copy()
        names = shared.pop("modes")
        basis = {"HE11_x": dict(branch="HE11"), "HE11_y": dict(branch="HE11", polarization_rad=pi/2),
                 "TE01": dict(branch="TE01"), "TM01": dict(branch="TM01")}
        if (not isinstance(names, list) or not names or "branch" in shared or "polarization_rad" in shared
                or not all(isinstance(m, str) and m in basis for m in names) or len(set(names)) != len(names)):
            raise ValueError("supply distinct fixed-axis fiber modes instead of branch and polarization_rad")
        branches = [dict(shared, **basis[m]) for m in names]
    n = len(branches)
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(channels, list) or len(channels) != 2*n
            or not all(isinstance(x, str) and x.strip() for x in channels)
            or len(set(channels)) != 2*n):
        raise ValueError("require source and distinct channels for both ends in mode order")
    if (not isinstance(frequencies_Hz, list) or not frequencies_Hz
            or any(type(v) not in (int, float) or not isfinite(v) for v in [start_nm, reference_ohm])
            or reference_ohm <= 0):
        raise ValueError("require frequencies, finite start plane and positive reference resistance")
    frequencies = sorted(map(_hz, frequencies_Hz), key=Fraction, reverse=True)
    wavelengths = [float(299792458000000000/Fraction(f)) for f in frequencies]
    if len(set(wavelengths)) != len(wavelengths):
        raise ValueError("frequencies must resolve distinct wavelengths")
    paths = [solvers[model](wavelengths_nm=wavelengths, **branch) for branch in branches]
    end = start_nm + parameters["length_nm"]
    if not isfinite(end) or (parameters["length_nm"] and end == start_nm):
        raise ValueError("unresolved reference planes")
    unit = "W/m" if model == "slab" else "W"
    ports = dict(channels=channels, reference_planes_nm=[start_nm]*n + [end]*n, power_unit=unit)
    samples = []
    for i, f in enumerate(frequencies):
        modes = [path["samples"][i] for path in paths]
        row = dict(frequency_Hz=f, wavelength_nm=wavelengths[i], **ports)
        missing = [dict(index=k, reason=m["status"]) for k, m in enumerate(modes) if m["through"] is None]
        if missing:
            row.update(status="unavailable_mode", reason=missing[0]["reason"], S=None)
            if n > 1:
                row.update(missing_modes=missing)
        else:
            matrix = [[[0,0] for _ in range(2*n)] for _ in range(2*n)]
            for k, mode in enumerate(modes):
                matrix[k][k+n] = matrix[k+n][k] = mode["through"]
            row.update(status="solved", passive=True, S=matrix)
        samples.append(row)
    count = sum(r["status"] == "solved" for r in samples)
    return dict(status="solved" if count == len(samples) else "partial" if count else "unresolved",
                solved=count, samples=samples, uncovered=[], paths=paths, phase="exp(-iwt)",
                power_unit=unit, basis="orthogonal_power_waves",
                tables=[dict(source=source, model=model, parameters=parameters,
                             reference_ohm=str(Fraction(str(reference_ohm))), **ports)])


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
