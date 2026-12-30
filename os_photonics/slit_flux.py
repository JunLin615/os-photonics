"""Signed z flux of coherent forward plane waves in air, at a common kx."""
import numpy as np


def fields(u, v, s, p):
    """Return Ex,Ey,Hx,Hy columns for unit normal flux s,p amplitudes."""
    v, s, p = np.asarray(v, float), np.asarray(s, complex), np.asarray(p, complex)
    if (v.ndim != 1 or not len(v) or v.shape != s.shape or v.shape != p.shape
            or not np.all(np.isfinite([s, p])) or not np.isscalar(u)):
        raise ValueError("expected finite matching angular samples")
    r = np.hypot(u, v)
    if not np.all(r < 1):
        raise ValueError("only strictly propagating waves in air")
    w = np.sqrt(1-r*r)
    a = np.divide(u, r, where=r > 0, out=np.ones_like(r))
    b = np.divide(v, r, where=r > 0, out=np.zeros_like(r))
    # s=(-b,a,0), p=s cross k. H in units absorbing the impedance.
    return np.column_stack((-b*s+a*w*p, a*s+b*w*p,
                            -a*w*s-b*p, -b*w*s+a*p))/np.sqrt(w[:, None])


def integrate(*, wavelength_nm, v, amplitudes, center_nm, width_nm, order):
    """Integrate coherent plane-wave sums over one interval by Gauss-Legendre."""
    v, f = np.asarray(v, float), np.asarray(amplitudes, complex)
    if (not 0 < wavelength_nm < np.inf or not 0 < width_nm < np.inf
            or not np.isfinite(center_nm) or type(order) is not int or order < 1
            or v.ndim != 1 or not len(v) or f.shape != (len(v), 4)
            or not np.isfinite(f).all() or not np.all(abs(v) < 1)):
        raise ValueError("invalid slit, order or field samples")
    x, weights = np.polynomial.legendre.leggauss(order)
    wave = 2j*np.pi/wavelength_nm*(center_nm+width_nm*x/2)
    ex, ey, hx, hy = (np.exp(wave[:, None]*v)@f).T
    flux = width_nm/2*(weights@(ex*hy.conj()-ey*hx.conj()).real)
    if not np.isfinite(flux):
        raise ArithmeticError("unresolved slit flux")
    return float(flux)


def correlations(*, wavelength_nm, dv, amplitudes):
    """Return positive spatial frequencies (including zero) and folded flux weights."""
    f = np.asarray(amplitudes, complex)
    if (not 0 < wavelength_nm < np.inf or not 0 < dv < 2
            or f.ndim != 2 or not len(f) or f.shape[1] != 4 or not np.isfinite(f).all()
            or (len(f)-1)*dv >= 2):
        raise ValueError("invalid uniform spectrum or window list")
    # Zero padding separates all linear lags. Negative lags contribute
    # their conjugates to the real part of the normal Poynting vector.
    n = len(f)
    ex, ey, hx, hy = np.fft.fft(f.T, n=2*n)
    corr = np.fft.ifft(ex*hy.conj()-ey*hx.conj())
    weights = corr[:n].copy()
    weights[1:] += corr[:n:-1].conj()
    freq = np.arange(n)*(dv/wavelength_nm)
    return freq, weights


def windows(*, wavelength_nm, dv, amplitudes, centers_nm, widths_nm):
    """Analytic slit integrals of a finite uniformly spaced angular sum."""
    c, w = np.asarray(centers_nm, float), np.asarray(widths_nm, float)
    if (c.ndim != 1 or not len(c) or w.shape != c.shape
            or not np.isfinite(c).all() or not np.all((w > 0) & (w < np.inf))):
        raise ValueError("invalid window list")
    freq, weights = correlations(wavelength_nm=wavelength_nm, dv=dv, amplitudes=amplitudes)
    result = np.array([width*(weights@(np.sinc(freq*width) *
                      np.exp(2j*np.pi*freq*center))).real for center, width in zip(c, w)])
    if not np.isfinite(result).all():
        raise ArithmeticError("unresolved angular sum")
    return result


def offset_model(*, freq, weights, width_nm):
    """Return flux(center_nm) and a global absolute second derivative bound per nm²."""
    freq, weights = np.asarray(freq, float), np.asarray(weights, complex)
    if (freq.ndim != 1 or not len(freq) or weights.shape != freq.shape
            or not np.isfinite(freq).all() or not np.isfinite(weights).all()
            or not 0 < width_nm < np.inf):
        raise ValueError("invalid correlation or width")
    omega = 2*np.pi*freq
    coeff = width_nm*np.sinc(freq*width_nm)*weights
    curvature = float(abs(coeff)@(omega**2))
    if not np.isfinite(curvature):
        raise ArithmeticError("unresolved curvature")

    def flux(center_nm):
        value = float((coeff@np.exp(1j*omega*center_nm)).real)
        if not np.isfinite(value):
            raise ArithmeticError("unresolved flux")
        return value

    return flux, curvature


def rectangles(*, wavelength_nm, du, dv, amplitudes, centers_nm, sizes_nm, angles_rad):
    """Signed air-side z flux over rotated rectangles on one plane, grid [u,v,field]."""
    f = np.asarray(amplitudes, complex)
    centers, sizes, angles = (np.asarray(x, float) for x in (centers_nm, sizes_nm, angles_rad))
    if (f.ndim != 3 or min(f.shape) < 1 or f.shape[2] != 4
            or not 0 < wavelength_nm < np.inf or not 0 < du < 2 or not 0 < dv < 2
            or (f.shape[0]-1)*du >= 2 or (f.shape[1]-1)*dv >= 2
            or angles.ndim != 1 or not angles.size or centers.shape != (len(angles), 2)
            or sizes.shape != centers.shape or np.any(sizes <= 0)
            or not all(np.isfinite(x).all() for x in (f, centers, sizes, angles))):
        raise ValueError("invalid angular array, spacing or rectangle")
    shape = tuple(2*n for n in f.shape[:2])
    ex, ey, hx, hy = (np.fft.fft2(v, s=shape, axes=(0,1)) for v in np.moveaxis(f, 2, 0))
    spectrum = np.fft.ifft2(ex*hy.conj()-ey*hx.conj())
    # Both signed lags are retained. Nyquist rows are zero by construction.
    x = np.fft.fftfreq(shape[0])[:, None]*(shape[0]*du/wavelength_nm)
    y = np.fft.fftfreq(shape[1])[None, :]*(shape[1]*dv/wavelength_nm)
    values = []
    for (cx, cy), (width, height), angle in zip(centers, sizes, angles):
        c, s = np.cos(angle), np.sin(angle)
        kernel = np.sinc(width*(c*x+s*y))*np.sinc(height*(c*y-s*x))
        phase = np.exp(2j*np.pi*(cx*x+cy*y))
        values.append(width*height*np.sum(spectrum*phase*kernel).real)
    if not np.isfinite(values).all():
        raise ArithmeticError("unresolved rectangle flux")
    return np.array(values)
