"""Cross flux of two monochromatic finite paths on a registered array."""
import json
from math import fsum
import sys

from .aperture_path import _path
from .finite_aperture import _pair, _detector, _number


def read(response, coherence):
    """Reuse a solved pixel response with complex <a* b> at unit arm variances."""
    if not _pair(coherence) or abs(complex(*coherence)) > 1:
        raise ValueError("expected complex coherence with magnitude at most one")
    if response["schema"] != "aperture_fringe/1":
        raise ValueError("expected aperture_fringe/1")
    a, b = response["individual_W"]
    c, s = response["real_W"], response["imag_W"]
    rows, cols = response["shape"]
    if (any(type(n) is not int or n <= 0 for n in (rows, cols)) or
            any(len(grid) != rows or any(len(row) != cols or not all(map(_number, row))
                                          for row in grid) for grid in (a, b, c, s))):
        raise ValueError("invalid pixel response")
    cross = [[coherence[0]*c[j][i]+coherence[1]*s[j][i]
              for i in range(cols)] for j in range(rows)]
    pixels = [[fsum((a[j][i], b[j][i], cross[j][i]))
               for i in range(cols)] for j in range(rows)]
    return dict(coherence=coherence, cross_W=cross, pixel_W=pixels, active_W=fsum(map(fsum, pixels)))


def solve(*, source, paths, coherence):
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
    report = dict(status="computed", source=source, arms=arms, response=response,
                  real_change_W=real["pixel_change_W"], imag_change_W=imag["pixel_change_W"],
                  observation=read(response, coherence))
    json.dumps(report, allow_nan=False)
    return report


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
