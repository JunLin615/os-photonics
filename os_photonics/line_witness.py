"""Check discrete spectral witnesses against moment intervals and broadened forces."""
from flint import arb, ctx
from .radial_enclosure import _real


def certify(*, basis, limits, positions, masses, mixing, bias, bits=224):
    """Integrate the calibrated signed broadening density over U in [-1,1].

    Supply positive relative masses. Positions may be rational strings.
    The caller must supply the matching polynomial basis from line_monitor.
    """
    if (not positions or len(positions) != len(masses) or len(basis) != 2
            or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require aligned atoms, models and precision")
    with ctx.workprec(bits):
        t = [arb(x) for x in positions]
        weights = list(map(_real, masses))
        q, b = _real(mixing), _real(bias)
        if (not 0 <= q <= 1 or not abs(3*b) <= 1
                or not all(x.is_finite() and -1 <= x <= 1 and (x.is_zero() or abs(x) > 0) for x in t)
                or not all(x > 0 for x in weights)):
            raise ValueError("invalid support, mass or conditional density")
        total = sum(weights)
        weights = [x/total for x in weights]
        moments = [sum(p*x**j for x, p in zip(t, weights)) for j in (1, 2, 3)]
        if not all(lo <= v <= hi for v, (lo, hi) in zip(moments, (limits["normalized_mean"],
                                                               limits["second"], limits["third"]))):
            return dict(status="outside", moments=moments)
        # Integrate up to degree 31 times a linear density by Gauss
        # quadrature exact to degree 33. Evaluate by Clenshaw.
        degree = max(len(row["coefficients_N"]) for row in basis)
        n = max(16, (degree+2)//2)
        rule = [arb.legendre_p_root(n, k, weight=True) for k in range(n)]

        def evaluate(c, x):
            a = d = arb(0)
            for term in reversed(c[1:]):
                a, d = term+2*x*a-d, a
            return c[0]+x*a-d

        values = []
        for row in basis:
            value = arb(0)
            for x, p in zip(t, weights):
                slope = 3*b*((x > 0)-(x < 0))
                value += p*sum(w*(1+slope*u)*evaluate(row["coefficients_N"], (1-q)*x+q*u)
                               for u, w in rule)/2
            values.append(value+arb(0, row["remainder_N"]))
        return dict(status="inside", moments=moments, force_N=values, normalized_masses=weights)
