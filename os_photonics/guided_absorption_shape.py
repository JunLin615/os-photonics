"""Depth shape of electric loss within each homogeneous optical layer."""
from .guided_feedback import pump_jacobian
from .guided_residual import _Disk
from .film_loads import _finite


def _waves(pump, t, radius):
    """Reflection at each layer center, referenced to the forward wave."""
    import numpy as np
    dn = complex(pump["dn_dK"], pump["dk_dK"])
    n = complex(*pump["n"])+dn*(t-pump["reference_K"])
    u = 2j*np.pi*pump["thickness_nm"]/(len(n)*pump["wavelength_nm"])
    below = _Disk(pump["substrate_n"])
    back = _Disk(0.)
    result = []
    for index, spread in zip(n[::-1], radius[::-1]):
        current = _Disk(index, abs(dn)*spread)
        r = (current+-below)*(current+below).inverse()
        p = (_Disk(u)*current).exponential()
        mid = (r+back)*(_Disk(1.)+r*back).inverse()*p
        result.append((_Disk(u)*current, mid))
        back, below = mid*p, current
    return result[::-1]


def _moments(z, rho, degree):
    """Centered moments of |exp(z*y)+rho*exp(-z*y)|² on [-1/2,1/2]."""
    import numpy as np
    coeff = np.array([1., abs(rho)**2, rho.conjugate(), rho])
    args = np.array([z.real, -z.real, 1j*z.imag, -1j*z.imag])
    if max(abs(args)) > 8:
        raise ValueError("phase too large for the centered optical moment series")
    # Expand the four exponentials in powers of 2*y.
    term = coeff.copy()
    moments = np.zeros(degree+1)
    powers = np.arange(degree+1)
    for j in range(160):
        moments += term.sum().real*((j+powers)%2 == 0)/(1+j+powers)
        term *= args/(j+1)
        if abs(term).max() < 1e-17 and j >= max(abs(args)):
            break
    else:
        raise ValueError("unresolved optical moment series")
    return moments/2.**powers


def absorption_shape(*, pump, temperature_K, radius_K, depths, degree=2):
    """Density relative to layer mean, and central depth moments.

    depths gives positions from 0 to 1 within each layer. Moments
    are about 1/2 in this same coordinate, at the nominal state.
    Point disks cover layer temperature changes up to radius_K.
    """
    import numpy as np
    t, x = np.asarray(temperature_K), np.asarray(depths)
    if (type(degree) is not int or degree < 0 or not _finite(radius_K) or radius_K < 0
            or x.ndim != 1 or not x.size or x.dtype.kind not in "fiu"
            or not np.isfinite(x).all() or x.min() < 0 or x.max() > 1):
        raise ValueError("check moment degree, temperature radius and normalized depths")
    loss = pump_jacobian(**pump, temperature_K=t)[0]
    if t.min()-radius_K < pump["valid_K"][0] or t.max()+radius_K > pump["valid_K"][1]:
        return dict(status="unresolved_range")
    y = x.astype(float)-.5
    moments, samples, errors = [], [], []
    try:
        for z, rho in _waves(pump, t, np.full(len(t), radius_K)):
            values = _moments(z.c, rho.c, degree)
            if values[0] <= 0:
                return dict(status="unresolved_integral")
            moments.append(values/values[0])
            def intensity(coord):
                phase = z*_Disk(coord)
                e = phase.exponential()+rho*(-phase).exponential()
                return (e*e.conj()).real()
            # Uniform radius for integral: bound each traveling-wave
            # exponential by its largest value anywhere in the cell.
            envelope = np.exp(abs(z.c.real)/2)
            delta = envelope*np.expm1(z.r/2)
            amp = (1+abs(rho.c))*envelope
            err = (1+abs(rho.c))*delta+rho.r*(envelope+delta)
            mean = _Disk(values[0], err*(2*amp+err))
            point = intensity(y)*mean.inverse()
            samples.append(point.c)
            errors.append(point.r)
    except ArithmeticError:
        return dict(status="unresolved_disk")
    if not all(np.isfinite(v).all() for v in (moments, samples, errors)):
        return dict(status="unresolved_numerical")
    return dict(status="computed", fractions=loss, moments=np.asarray(moments),
                density=np.asarray(samples), error=np.asarray(errors))


def shape_witness(*, settings, depths):
    """Lower bound on each worst relative density error using x=0 and phase zero."""
    import numpy as np
    from .guided_lateral import _project
    from .guided_smooth import smooth_bound

    test = smooth_bound(**settings)
    if settings["incident_W"][0]+settings["peak_W"][0] <= 0:
        return dict(status="unilluminated_witness")
    if test["status"] != "local":
        return dict(status="unresolved_feedback")
    q = np.asarray(settings["power_W"])
    _, project = _project(settings["thermal"], settings["length_m"], q.shape[1], settings["modes"],
                          [j*settings["frequency_Hz"] for j in range(len(q))], settings["edges"])
    coeff = project(q).real.sum(axis=2)
    t = settings["bath_K"]+coeff[0]+2*coeff[1:].sum(axis=0)
    row = absorption_shape(pump=settings["pump"], temperature_K=t, radius_K=test["error_K"], depths=depths)
    if row["status"] != "computed":
        return row
    diff = abs(row["density"]-1)-row["error"]
    return dict(status="bounded", lower=np.maximum(0., diff.max(axis=1)),
                depths=np.asarray(depths)[diff.argmax(axis=1)], center_K=t,
                radius_K=test["error_K"], moments=row["moments"])
