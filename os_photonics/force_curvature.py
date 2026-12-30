"""Cauchy bound for a fixed-index half-core ramp with reverse amplitude i."""
from flint import arb, ctx
from .radial_enclosure import _real


def bound(*, radius_nm, wavelength_nm, irradiance_W_m2, mean_index,
          gradient_extent, disk, bits=224):
    """Upper bound |d²F/dd²| in N for real |d| <= gradient_extent.

    Use decimal strings or integers and a positive complex-gradient
    disk radius. Both waves share one unit lab Jones vector in vacuum.
    """
    if type(bits) is not int or not 96 <= bits <= 512 or len(mean_index) != 2:
        raise ValueError("expected supported precision and index pair")
    with ctx.workprec(bits):
        R, wave, I, limit, r, a, b = map(_real, (
            radius_nm, wavelength_nm, irradiance_W_m2, gradient_extent, disk, *mean_index))
        if not (R > 0 and wave > 0 and I > 0 and limit >= 0 and r > 0):
            raise ValueError("expected positive dimensions and disk and nonnegative extent")
        g = arb(17)/32
        distance = g*(limit+r)
        if not (a > distance and b > g*r):
            return dict(status="unresolved", reason="disk may lose strict passivity")
        eta = 2*(a-distance)*(b-g*r)
        # |n²-1| = |n-1| |n+1|, triangle inequality about the mean.
        contrast = (((a-1)**2+b*b).sqrt()+distance)*(((a+1)**2+b*b).sqrt()+distance)
        area = (2*arb.pi()/wave)*(8*arb.pi()*R**3/3)*contrast**2/eta
        force = 2*area*I/(10**18*299792458)
        curvature = 2*force/r**2
        if not curvature.is_finite():
            raise ArithmeticError("nonfinite curvature enclosure")
        return dict(status="bounded", curvature_N=curvature.upper(),
                    analytic_force_N=force.upper(), loss_floor=eta.lower())


def bracket(*, left_N, right_N, half_width, curvature_N, minimum_N):
    """Check a real root from endpoint balls and a uniform curvature cap.

    Use Arb values under the caller's active precision.
    """
    if not (half_width > 0 and curvature_N >= 0 and minimum_N >= 0 and
            all(x.is_finite() for x in (left_N, right_N, half_width, curvature_N, minimum_N))):
        raise ValueError("invalid endpoint balls or bounds")
    slope = (right_N-left_N)/(2*half_width)
    variation = curvature_N*half_width
    strong = abs(left_N) > minimum_N and abs(right_N) > minimum_N
    opposite = strong and left_N*right_N < 0
    monotone = abs(slope) > variation
    return dict(strong=strong, opposite=opposite, monotone=monotone,
                unique=opposite and monotone, slope_N=slope, variation_N=variation)
