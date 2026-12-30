"""Continuous-film periodic perturbations by harmonic balance."""
from .film_loads import _finite
from .guided_depth_cycle import depth_cycle, _grid


def _loss(pump, temperature, d, power):
    """Return optical dissipation per unit fractional depth and its Jacobian."""
    import numpy as np
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    index = complex(*pump["n"])+slope*(temperature-pump["reference_K"])
    eps, delta = index**2, 2*index*slope
    eye = np.eye(len(d))
    wave = d @ d+(b*b*eps)[:, :, None]*eye
    wave[:, 0] = d[0]
    wave[:, 0, 0] += 1j*b
    wave[:, -1] = d[-1]
    wave[:, -1, -1] -= 1j*b*pump["substrate_n"]
    rhs = np.zeros_like(index)
    rhs[:, 0] = 2j*b
    field = np.linalg.solve(wave, rhs[..., None])[..., 0]
    # Only interior Helmholtz rows depend on the index.
    source = -b*b*(delta*field)[:, :, None]*eye
    source[:, [0, -1]] = 0.
    response = np.linalg.solve(wave, source)
    factor = b*power[:, None]
    loss = factor*eps.imag*abs(field)**2
    jac = (factor*delta.imag*abs(field)**2)[:, :, None]*eye
    jac += 2*((factor*eps.imag*field.conj())[:, :, None]*response).real
    return loss, jac


def depth_floquet(*, sidebands, multiplier=1., **settings):
    """Build a characteristic matrix for complex growth rates in 1/s.

    Use depth_cycle settings and positive sideband count. The multiplier
    scales only the derivative. No pole exclusion by thermal inversion.
    """
    import numpy as np
    phases = settings["phases"]
    if (type(sidebands) is not int or sidebands < 1 or not _finite(multiplier)
            or type(phases) is not int or phases <= 4*sidebands):
        raise ValueError("check derivative multiplier and Fourier grid")
    base = depth_cycle(**settings)
    if base["status"] != "computed":
        return dict(status=base["status"], stage="base", base=base)
    d = _grid(settings["degree"])[0]
    n = len(d)
    t = settings["bath_K"]+np.fft.irfft(base["rise_fourier_K"], n=phases, axis=0, norm="forward")
    power = settings["incident_W"]+settings["peak_W"]*np.cos(2*np.pi*np.arange(phases)/phases)
    _, jac = _loss(settings["pump"], t, d, power)
    j = np.arange(-sidebands, sidebands+1)
    harmonics = np.fft.fft(multiplier*jac, axis=0, norm="forward")
    blocks = harmonics[j[:, None]-j[None, :]]
    thermal = settings["thermal"]
    film, area = thermal["cap"], thermal["area_m2"]
    height, k = thermal["height_m"], thermal["conductivity_W_mK"]
    capacity = area*film["thickness_m"]*film["capacity_J_m3K"]
    resistance = film["thickness_m"]/(area*film["conductivity_W_mK"])
    diagonal = np.arange(len(j))
    blocks[diagonal, diagonal] += (d @ d)/resistance
    blocks[:, :, [0, -1]] = 0
    blocks[diagonal, diagonal, 0] = d[0]
    eye = np.eye(n)

    def matrix(rate_per_s):
        # Q + T''/R - s C T = 0. Continue T, F=-T'/R to the bath
        # through the contact and support without dividing by cosh(u).
        rates = complex(rate_per_s)+2j*np.pi*settings["frequency_Hz"]*j
        u = height*np.sqrt(rates*thermal["capacity_J_m3K"]/k)
        sinhc = np.divide(np.sinh(u), u, out=np.ones_like(u), where=u != 0)
        bath = np.cosh(u)
        load = (bath*film["contact_m2K_W"]+height*sinhc/k)/area
        a = blocks.copy()
        a[diagonal, diagonal, 1:-1] -= rates[:, None, None]*capacity*eye[1:-1]
        a[diagonal, diagonal, -1] = bath[:, None]*eye[-1]+load[:, None]*d[-1]/resistance
        m = a.transpose(0, 2, 1, 3).reshape(len(j)*n, -1)
        if not np.isfinite(m).all():
            raise ArithmeticError("nonfinite characteristic matrix")
        return m

    return dict(status="computed", matrix=matrix, base=base)


def real_mode(matrix, low, high):
    """Seek one sign-changing real root, returning its relative singular value."""
    import numpy as np
    from scipy.optimize import bisect
    if not (_finite(low) and _finite(high) and low < high):
        raise ValueError("need an ordered bracket")

    def scaled(rate):
        a = matrix(rate)
        return a/np.max(abs(a), axis=1, keepdims=True)

    def sign(rate):
        return np.sign(np.linalg.slogdet(scaled(rate))[0].real)

    if sign(low)*sign(high) > 0:
        return dict(status="unresolved_bracket")
    rate = bisect(sign, low, high, xtol=1e-8)
    singular = np.linalg.svd(scaled(rate), compute_uv=False)
    return dict(status="candidate", rate_per_s=rate, relative_residual=singular[-1]/singular[0],
                singular_ratio=singular[-1]/singular[-2])
