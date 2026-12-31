"""Cross flux of two monochromatic finite paths on a registered array."""
import json
from math import fsum, pi, sin, cos
import sys

from .aperture_path import _path
from .finite_aperture import _pair, _detector, _number


def read(response, coherence):
    """Reuse a solved pixel response with complex <a* b> at unit arm variances."""
    if not _pair(coherence) or abs(complex(*coherence)) > 1:
        raise ValueError("expected complex coherence with magnitude at most one")
    if response["schema"] != "aperture_fringe/1":
        raise ValueError("expected aperture_fringe/1")
    return _evaluate(response, [coherence]*response["shape"][0], coherence)


def _evaluate(response, factors, coherence):
    a, b = response["individual_W"]
    c, s = response["real_W"], response["imag_W"]
    rows, cols = response["shape"]
    if (any(type(n) is not int or n <= 0 for n in (rows, cols)) or
            any(len(grid) != rows or any(len(row) != cols or not all(map(_number, row))
                                          for row in grid) for grid in (a, b, c, s))):
        raise ValueError("invalid pixel response")
    cross = [[factors[j][0]*c[j][i]+factors[j][1]*s[j][i]
              for i in range(cols)] for j in range(rows)]
    pixels = [[fsum((a[j][i], b[j][i], cross[j][i]))
               for i in range(cols)] for j in range(rows)]
    return dict(coherence=coherence, cross_W=cross, pixel_W=pixels, active_W=fsum(map(fsum, pixels)))


def expose(response, coherence, *, start_s, duration_s, row_delay_s=0):
    """Average difference-frequency flux over a rectangular shutter per row."""
    if response["schema"]!="aperture_beat/1" or not _pair(coherence) or abs(complex(*coherence))>1:
        raise ValueError("expected beat response and valid complex coherence")
    if not all(map(_number,[start_s,duration_s,row_delay_s])) or duration_s<=0:
        raise ValueError("supply finite gate times with positive duration")
    a,b = response["wavelengths_nm"]
    if not all(_number(x) and x>0 for x in (a,b)):
        raise ValueError("positive vacuum wavelengths required")
    beat = 299792458e9*(a-b)/(a*b)
    x = pi*beat*duration_s
    envelope = sin(x)/x if x else 1.
    factors = []
    for j in range(response["shape"][0]):
        center = fsum([start_s,j*row_delay_s,duration_s/2])
        phase = -2*pi*beat*center
        z = complex(*coherence)*envelope*complex(cos(phase),sin(phase))
        factors.append([z.real,z.imag])
    result = _evaluate(response,factors,coherence)
    return dict(result,beat_Hz=beat,row_coherence=factors,start_s=start_s,duration_s=duration_s,
                row_delay_s=row_delay_s,active_J=result["active_W"]*duration_s,
                pixel_J=[[v*duration_s for v in row] for row in result["pixel_W"]])


def solve(*, source, paths, coherence, gate=None):
    """Compute two quadratures of the signed, normal interference flux."""
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(paths, list) or len(paths) != 2):
        raise ValueError("supply source and two aperture paths")
    samples, arms, detectors = [], [], []
    geometry = None
    for path in paths:
        result = _path(**path, capture=samples.append)
        last = result["steps"][-1]
        if "detector" not in last:
            raise ValueError("a final detector is required on each path")
        d = last["detector"]
        setup = {k: d[k] for k in ("shape", "center_nm", "pitch_nm", "active_nm", "fine_samples_per_axis")}
        setup.update(frame=last["frame"], n=last["plane"]["n"],
                     wavelength_nm=last["plane"]["wavelength_nm"])
        if gate is not None:
            setup.pop("wavelength_nm")
        if geometry is not None and setup != geometry:
            raise ValueError("final medium, wavelength, detector, frame and quadrature must match")
        geometry = setup
        arms.append(result)
        detectors.append(d)

    def cross_components(x, y):
        a, b = [sample(x, y) for sample in samples]
        # Re[gamma (Eb x Ha* + Ea* x Hb)] / 2
        term = (b[0]*a[4].conjugate()-b[1]*a[3].conjugate()
                + a[0].conjugate()*b[4]-a[1].conjugate()*b[3])/2
        return term.real, -term.imag

    spec = paths[0]["steps"][-1]["detector"]
    real = _detector(spec, cross_components, flux_density=lambda c, s: c)
    imag = _detector(spec, cross_components, flux_density=lambda c, s: s)
    response = dict(geometry, schema="aperture_fringe/1", source=source,
                    individual_W=[d["pixel_W"] for d in detectors],
                    real_W=real["pixel_W"], imag_W=imag["pixel_W"])
    if gate is None:
        observation = read(response, coherence)
    else:
        response.update(schema="aperture_beat/1",wavelengths_nm=[
            arm["steps"][-1]["plane"]["wavelength_nm"] for arm in arms])
        observation = expose(response,coherence,**gate)
    report = dict(status="computed", source=source, arms=arms, response=response,
                  real_change_W=real["pixel_change_W"], imag_change_W=imag["pixel_change_W"],
                  observation=observation)
    json.dumps(report, allow_nan=False)
    return report


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
