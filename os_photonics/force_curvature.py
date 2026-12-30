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


def cubic(*, outer, inner, half_width, disk, analytic_force_N, minimum_N):
    """Cauchy derivative bound on a real segment from two symmetric pairs.

    Use Arb balls in negative, positive order at ±half_width and
    ±half_width/2 respectively. The analytic cap must cover the full
    complex disk around the common center. variation_N encloses the
    computed bound, so use its upper endpoint for a scalar cap.
    """
    h, r, M = half_width, disk, analytic_force_N
    if not (0 < h < r and M >= 0 and minimum_N >= 0 and
            len(outer) == len(inner) == 2 and all(v.is_finite() for v in
            (h, r, M, minimum_N, *outer, *inner))):
        raise ValueError("expected two signed pairs and a larger analytic disk")

    def parts(pair, ratio):
        remainder = M*ratio**4/(1-ratio)
        left, right = [x+arb(0, remainder) for x in pair]
        return (right-left)/2, (right+left)/2

    q = h/r
    odd, even = parts(outer, q)
    half_odd, half_even = parts(inner, q/2)
    # Scaled coefficients in t=(d-center)/h.
    a1 = (8*half_odd-odd)/3
    a2 = 4*(even-half_even)/3
    a3 = 4*(odd-2*half_odd)/3
    derivative_tail = M*q**4*(4-3*q)/(1-q)**2
    variation = 2*abs(a2)+3*abs(a3)+derivative_tail
    monotone = abs(a1) > variation
    strong = all(abs(x) > minimum_N for x in (*outer, *inner))
    opposite = strong and outer[0]*outer[1] < 0
    return dict(strong=strong, opposite=opposite, monotone=monotone,
                unique=opposite and monotone, center_slope_N=a1/h,
                variation_N=variation/h, derivative_tail_N=derivative_tail/h)


def derivative(*, nodes, values, half_width, disk, analytic_force_N, method="direct"):
    """Enclose the derivative of a real analytic function on the target interval.

    Give distinct scaled nodes in [-1,1] and Arb values at center+h*node.
    Supply an analytic modulus cap on the complex disk about the center.
    """
    from flint import arb_mat

    h, r, M = half_width, disk, analytic_force_N
    n = len(nodes)
    if not (2 <= n == len(values) and 0 < h < r and M >= 0
            and all(x.is_finite() for x in (h, r, M, *values, *nodes))
            and all(abs(t) <= 1 for t in nodes)
            and all(not t.overlaps(u) for i, t in enumerate(nodes) for u in nodes[:i])):
        raise ValueError("use distinct interior or endpoint nodes and a larger analytic disk")
    q = h/r
    matrix, rhs = [], []
    for t, value in zip(nodes, values):
        u = abs(t)*q
        matrix.append([arb(1)]+[t**j for j in range(1, n)])
        rhs.append([value+arb(0, M*u**n/(1-u))])
    V = arb_mat(matrix)
    direct = V.solve(arb_mat(rhs))
    coefficients = direct
    if method in ("inverse", "shared"):
        inv = V.inv()
        coefficients = inv*arb_mat(rhs)
        if method == "shared":
            if n > 20:
                raise ValueError("use at most 20 nodes for shared powers")
            data = []
            for t, value in zip(nodes, values):
                u = abs(t)*q
                data.append([value+arb(0, M*u**20/(1-u))])
            coefficients = inv*arb_mat(data)
            # Each omitted power has one coefficient across all observations.
            for degree in range(n, 20):
                column = inv*arb_mat([[t**degree] for t in nodes])
                for i in range(n):
                    coefficients[i, 0] += arb(0, M*q**degree*abs(column[i, 0]))
        if not all(coefficients[j, 0].overlaps(direct[j, 0]) for j in range(n)):
            raise ArithmeticError("disjoint derivative enclosures")
    elif method != "direct":
        raise ValueError("unknown enclosure method")
    tail = M*q**n*(n-(n-1)*q)/(1-q)**2
    variation = tail+sum(j*abs(coefficients[j, 0]) for j in range(2, n))
    # Sum j(j-1) q^j from n onwards, without cancellation near q=1.
    tail2 = M*q**n*(n*(n-1)/(1-q)+2*n*q/(1-q)**2+2*q*q/(1-q)**3)
    curvature = tail2+sum(j*(j-1)*abs(coefficients[j, 0]) for j in range(2, n))
    slope = coefficients[1, 0]
    if not all(x.is_finite() for x in (slope, variation, curvature)):
        raise ArithmeticError("unresolved Taylor coefficient solve")
    return dict(curvature_N=(curvature/h**2).upper(),
                slope_N=slope/h, variation_N=(variation/h).upper(),
                tail_N=(tail/h).upper(), monotone=abs(slope) > variation)
