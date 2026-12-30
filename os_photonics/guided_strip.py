"""Continuum differential reflection from a perfectly guided, zero-nu slab."""
from math import cos, exp, expm1, fsum, isfinite, pi, sin, sqrt, tanh

from .film_loads import _finite, _vector


def _thermal(k, depth):
    # Integral of sinh(k s) cosh(r s)/(k cosh(k H) cosh(r H))
    # from s=0 to H, r=k/sqrt(2). Avoid hyperbolic overflow and
    # cancellation for small arguments of cosh(x)-1.
    a, b = 1+1/sqrt(2), 1-1/sqrt(2)
    x = k*depth
    z = exp(-sqrt(2)*x)
    return ((expm1(-a*x)/k)**2/a + z*(expm1(-b*x)/k)**2/b)/((1+exp(-2*x))*(1+z))


def guided_strip(*, width_m, depth_m, strip_m, probe_m, flux_W_m2, pressure_Pa,
                 conductivity_W_mK, E_Pa, alpha_per_K, modes):
    """Return double-pass OPD at the second probe minus the first (m).

    The uniform strip spans the full y dimension. Both probes lie on z=0.
    Heat enters the slab and positive normal pressure acts along +z.
    Lateral motion is fixed throughout, rear temperature and displacement
    are fixed, and the sides are insulated and free of axial shear.
    Tail estimates exclude floating-point and model errors.
    """
    if (not all(_finite(v) and v > 0 for v in (width_m, depth_m, conductivity_W_mK, E_Pa))
            or not all(map(_finite, (flux_W_m2, pressure_Pa, alpha_per_K))) or flux_W_m2 < 0
            or not _vector(strip_m, 2) or not 0 <= strip_m[0] < strip_m[1] <= width_m
            or not _vector(probe_m, 2) or not all(0 <= v <= width_m for v in probe_m)
            or type(modes) is not int or modes < 1):
        raise ValueError("expected physical slab parameters, ordered strip, two front x "
                         "coordinates and a positive mode count")
    h = -alpha_per_K*flux_W_m2/conductivity_W_mK
    p = pressure_Pa/E_Pa
    edges = [(sign, x/width_m) for sign, x in zip((-1, 1), strip_m) if 0 < x < width_m]
    a, b = (x/width_m for x in probe_m)

    def term(n):
        phase = n*pi
        k = phase/width_m
        r = k/sqrt(2)
        if not edges or a == b:
            return 0., 0.
        jump = fsum(sign*sin(phase*x) for sign, x in edges)
        weight = 4*jump/phase*(cos(phase*b)-cos(phase*a))
        return weight*h*_thermal(k, depth_m), weight*p*tanh(r*depth_m)/r

    # The spatially uniform term cancels in this readout.
    def blocks():
        for start in range(1, modes+1, 1024):
            h_terms, p_terms = zip(*(term(n) for n in range(start, min(start+1024, modes+1))))
            yield fsum(h_terms), fsum(p_terms)

    heat, force = map(fsum, zip(*blocks()))
    factor = 8*len(edges)/pi if probe_m[0] != probe_m[1] else 0.
    length = width_m/pi/modes
    dh = factor*abs(h)*length**2/2
    df = factor*abs(p)*length*sqrt(2)
    if not all(map(isfinite, (heat, force, heat+force, dh, df, dh+df))):
        raise ValueError("nonfinite strip response")
    return dict(opd_m=dict(heat=heat, force=force, joint=heat+force),
                tail_m=dict(heat=dh, force=df, joint=dh+df))
