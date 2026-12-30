"""Continuous film optical feedback bound on a prescribed temperature interval."""
from .guided_feedback import pump_jacobian
from .film_loads import _finite, _vector
from .guided_resistance import _resistance


def green_bound(*, pump, thermal, interval_K, segments):
    """Bound source sensitivity per incident watt relative to thermal dissipation.

    Assumes arbitrary depth profiles confined to the stated interval and
    a linear refractive index law. No equilibrium or orbit existence claim.
    """
    import numpy as np
    _validate(pump, thermal, interval_K, segments)
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    rear = pump["substrate_n"]
    center = .5*sum(interval_K)
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    index = complex(*pump["n"])+slope*(center-pump["reference_K"])
    dn = abs(slope)*.5*(interval_K[1]-interval_K[0])
    change = dn*(2*abs(index)+dn)
    w = b*index
    wronskian = w*np.sin(w)+1j*b*(rear+1)*np.cos(w)+b*rear*np.sin(w)/index
    x = (np.arange(segments)+.5)/segments

    def envelope(z, admittance):
        # Taylor remainder after the linear term for either fundamental
        # solution. The length of each half segment is 1/(2 segments).
        v = np.cos(w*z)-1j*admittance*np.sin(w*z)/index
        derivative = -w*np.sin(w*z)-1j*b*admittance*np.cos(w*z)
        h = .5/segments
        second = abs(w)**2*(1+admittance/abs(index))*np.cosh(abs(w.imag))
        return (np.maximum(abs(v-h*derivative), abs(v+h*derivative))+.5*h*h*second,
                np.maximum(0., abs(v)-h*abs(derivative)-.5*h*h*second))

    left, _ = envelope(x, 1.)
    right, minimum = envelope(1-x, rear)
    i = np.arange(segments)
    kernel = (b*b/(segments*abs(wronskian))*left[np.minimum.outer(i, i)]
              *right[np.maximum.outer(i, i)])
    ratio = float(max(kernel.sum(axis=1))*change)
    if not ratio < 1:
        return dict(status="unresolved_inverse", ratio=ratio)
    inverse = np.linalg.inv(np.eye(segments)-change*kernel)
    field = inverse @ (2*b*right/abs(wronskian))
    gram, time = _resistance(thermal, np.arange(segments)/segments)
    trace = np.sqrt(np.diag(gram))
    lower = np.maximum(0., 2*b*minimum/abs(wronskian)-change*(kernel @ field))
    prime = 2*(abs(index)+dn)*abs(slope)
    field_derivative = inverse @ (kernel @ (prime*field*trace))
    loss = abs((index**2).imag)+change
    direct = (abs((2*index*slope).imag)+2*dn*abs(slope))*field**2*trace**2
    indirect = 2*loss*field*field_derivative*trace
    beta = float(b*np.mean(direct+indirect))
    if not np.isfinite(beta):
        return dict(status="unresolved_numerical")
    return dict(status="computed", ratio=ratio, relative_source_per_W=beta,
                field_upper=field, field_lower=lower, time_bound_s=time, direct_per_W=float(b*np.mean(direct)),
                indirect_per_W=float(b*np.mean(indirect)))


def _validate(pump, thermal, interval_K, segments):
    import numpy as np
    cap = thermal["cap"]
    if (type(segments) is not int or segments < 1 or not _vector(interval_K, 2)
            or interval_K[0] > interval_K[1]
            or not all(_finite(v) and v > 0 for v in (thermal["area_m2"], thermal["height_m"],
                                                      cap["thickness_m"]))
            or not all(_finite(v[k]) and v[k] > 0 for v in (thermal, cap)
                       for k in ("conductivity_W_mK", "capacity_J_m3K"))
            or not _finite(cap["contact_m2K_W"]) or cap["contact_m2K_W"] < 0
            or not np.isclose(cap["thickness_m"], pump["thickness_nm"]*1e-9, rtol=1e-12, atol=0)):
        raise ValueError("check temperature interval, thermal layers and segment count")
    pump_jacobian(**pump, temperature_K=interval_K)
