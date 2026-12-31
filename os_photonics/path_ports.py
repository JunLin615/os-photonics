"""Portable matched modal two-port without fixture components."""
from fractions import Fraction
import json
from math import isfinite
import sys

from .touchstone import _hz, fiber_path, slab_path, vector_path


def solve(*, source, channels, frequencies_Hz, model, parameters, reference_ohm, start_nm=0):
    """Build a sampled report for port_receiver and Touchstone export."""
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(channels, list) or len(channels) != 2
            or not all(isinstance(x, str) and x.strip() for x in channels)
            or channels[0] == channels[1]):
        raise ValueError("require a source and two distinct channel names")
    solvers = {"fiber": fiber_path, "slab": slab_path, "vector": vector_path}
    if model not in solvers or not isinstance(parameters, dict) or "wavelengths_nm" in parameters:
        raise ValueError("choose fiber, slab or vector with path parameters excluding wavelengths")
    if (not isinstance(frequencies_Hz, list) or not frequencies_Hz
            or any(type(v) not in (int, float) or not isfinite(v) for v in [start_nm, reference_ohm])
            or reference_ohm <= 0):
        raise ValueError("require frequencies, finite start plane and positive reference resistance")
    frequencies = sorted(map(_hz, frequencies_Hz), key=Fraction, reverse=True)
    wavelengths = [float(299792458000000000/Fraction(f)) for f in frequencies]
    if len(set(wavelengths)) != len(wavelengths):
        raise ValueError("frequencies must resolve distinct wavelengths")
    path = solvers[model](wavelengths_nm=wavelengths, **parameters)
    end = start_nm + parameters["length_nm"]
    if not isfinite(end) or (parameters["length_nm"] and end == start_nm):
        raise ValueError("unresolved reference planes")
    unit = "W/m" if model == "slab" else "W"
    ports = dict(channels=channels, reference_planes_nm=[start_nm, end], power_unit=unit)
    samples = []
    for f, mode in zip(frequencies, path["samples"]):
        row = dict(frequency_Hz=f, wavelength_nm=mode["wavelength_nm"], **ports)
        t = mode["through"]
        if t is None:
            row.update(status="unavailable_mode", reason=mode["status"], S=None)
        else:
            row.update(status="solved", passive=True, S=[[[0,0], t], [t, [0,0]]])
        samples.append(row)
    count = sum(r["status"] == "solved" for r in samples)
    return dict(status="solved" if count == len(samples) else "partial" if count else "unresolved",
                solved=count, samples=samples, uncovered=[], paths=[path], phase="exp(-iwt)",
                power_unit=unit, basis="orthogonal_power_waves",
                tables=[dict(source=source, model=model, parameters=parameters,
                             reference_ohm=str(Fraction(str(reference_ohm))), **ports)])


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
