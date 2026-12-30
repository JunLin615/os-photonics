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
