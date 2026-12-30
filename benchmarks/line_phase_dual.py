"""Uniform phase exclusion using derivative correlation, #1110 comment 8238241565."""
from decimal import Decimal
from fractions import Fraction as F
import json
from pathlib import Path

from flint import ctx
import numpy as np
from scipy.optimize import linprog

from os_photonics.line_metamer import moments, spectrum
from os_photonics.line_monitor import prepare
from os_photonics.line_phase_dual import budget, excludes
from os_photonics.line_uniform import response


def proposal(kernels, target):
    x = np.r_[np.linspace(-1, 1, 1025), -.001, .001]
    rho = np.clip(x/.001, -1, 1)
    values = []
    for kernel in kernels:
        a, b = [np.polynomial.polynomial.polyval(x, [float(v)*1e23 for v in p]) for p in kernel]
        values.append(a+rho*b)
    # Fit F'-lambda F jointly in both quadratures using a common
    # multiplier. Penalize sine residuals with the phase half-width.
    matrix, rhs = [], []
    for j, derivative in enumerate((values[1], -values[0])):
        for sign in (-1, 1):
            row = np.zeros((len(x), 9))
            row[:, 0] = sign*values[j]
            if target is not None:
                for k in range(1, 4):
                    row[:, 3*j+k] = sign*(x**k-float(target[k]))
            row[:, 7+j] = -1
            matrix.append(row)
            rhs.append(sign*derivative)
    result = linprog([0]*7+[1, .001], np.vstack(matrix), np.concatenate(rhs),
                     bounds=[(None, None)]*7+[(0, None)]*2)
    assert result.success
    slopes = [[F(float(z))/10**23 for z in row] for row in result.x[1:7].reshape(2, 3)]
    return F(float(result.x[0])), slopes if target is not None else None


def study(request):
    setup, options = request["setup"], request["alternatives"]
    model = prepare(models=setup["models"], band=dict(setup["band"], quadrature=True))[0]
    kernels = [response(model[key], options["mixing"], options["bias"])
               for key in ("coefficients_N", "quadrature_N")]
    for target in (None, moments(spectrum(**options["spectra"][0]))):
        multiplier, slopes = proposal(kernels, target)
        for panels in (256, 1024):
            for m, k in ((5, 4), (7, 5)):
                for error in ("0", "1e-8"):
                    bounds = budget(cosine=kernels[0], sine=kernels[1], remainder_N=model["remainder_N"],
                                    transition=".001", raw_degree=m, signed_degree=k,
                                    half_error=error, radius_rad=".001", panels=panels,
                                    multiplier=multiplier, target=target, slopes=slopes)

                    def sufficient(d):
                        return excludes(bounds, half_separation_rad=str(Decimal(d).scaleb(-9)),
                                        floor_N=request["frame"]["floor_N"])
                    a, b = 0, 17537
                    assert sufficient(a) and not sufficient(b)
                    while b-a > 1:
                        mid = (a+b)//2
                        if sufficient(mid):
                            a = mid
                        else:
                            b = mid
                    yield dict(fixed=target is not None, panels=panels, raw=m, signed=k, error=error,
                               multiplier=str(multiplier), sufficient_nrad=a, unresolved_nrad=b,
                               **{k: str(v) for k, v in bounds.items()})


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/line_equal.json"
    with ctx.workprec(224):
        for row in study(json.loads(path.read_text())):
            print(json.dumps(row))
