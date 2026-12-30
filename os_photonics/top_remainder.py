"""Position-uniform cubic deposition and steady stencil error in a mixed cube."""
from fractions import Fraction
from math import isfinite, nextafter, inf


def _upper(x):
    y = nextafter(float(x.upper()), inf)
    if not isfinite(y) or not x < y:
        raise ArithmeticError("unresolved upper endpoint")
    return y


def bounds(*, length_m, conductivity_W_mK, total_W, cells, mode, method="cubic"):
    """Exact-model absolute errors for interior positive deposition, in K."""
    from flint import arb
    if (method not in ("cubic","gaussian5") or type(cells) is not int
            or cells < (6 if method == "gaussian5" else 4) or len(mode) != 2 or
            any(type(i) is not int or not 0 <= i < cells for i in mode)):
        raise ValueError("need two mode orders below the grid size and N >= 4")
    def positive(value):
        if type(value) not in (int, float) or not isfinite(value) or value <= 0:
            raise ValueError("expected a finite positive physical scale")
        # Cover both the binary input and its shortest decimal representation.
        f = Fraction(value)
        return (arb(f.numerator)/f.denominator).union(arb(str(value)))

    scale = positive(total_W)/(positive(length_m)*positive(conductivity_W_mK))
    if not any(mode):
        return dict(deposition_K=0., stencil_K=0., combined_K=0.)
    a, b = (arb.pi()*i for i in mode)
    q = (a*a+b*b).sqrt()
    s = sum((v/(2*cells)).sin()**2 for v in (a,b)).sqrt()
    grid = 2*cells*s.asinh()
    # The cubic product measure has isotropic covariance, zero third
    # moments and fourth moments <= 1/3 along each unit direction.
    deposition = scale*q**3/(27*cells**4)
    if method == "gaussian5":
        deposition = scale*2*q**5/(225*cells**6)
    stencil = scale*(1/(2*cells*s)-1/q+(q-grid)/q)
    return dict(deposition_K=_upper(deposition), stencil_K=_upper(stencil),
                combined_K=_upper(deposition+stencil))
