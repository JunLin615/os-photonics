"""Interior E for a constant core and a linear shell. Optional SciPy."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn, spherical_yn, eval_legendre


def electric(*, points_nm, wavelength_nm, radius_nm, core, edge, jones=(1, 0),
             counter=0j, order=12):
    """Beam-frame E at N Cartesian points for a half-radius core in vacuum.

    Complex absolute indices, exp(-i omega t), unit Jones vector for
    both beams, counter is the reverse amplitude at the centre.
    """
    points = np.asarray(points_nm, dtype=float)
    pol = np.asarray(jones, dtype=complex)
    if (points.ndim != 2 or points.shape[1] != 3 or not len(points)
            or not np.isfinite(points).all() or pol.shape != (2,)
            or not abs(np.linalg.norm(pol)-1) <= 1e-12 or not np.isfinite(counter)
            or type(order) is not int or not 1 <= order <= 19
            or not wavelength_nm > 0 or not radius_nm > 0
            or not all(1 <= n.real <= 2 and 0 <= n.imag <= .2 for n in (core, edge))):
        raise ValueError("expected finite points, normalized Jones pair and supported indices")
    x = 2*np.pi*radius_nm/wavelength_nm
    t = np.linalg.norm(points, axis=1)/radius_nm
    if not .5 <= x <= 3 or np.any(t > 1):
        raise ValueError("expected size in [.5,3] and points within the sphere")
    l = np.arange(1, order+1)
    L = l*(l+1)
    core = complex(core)
    z0 = core*x/2
    norm = z0*spherical_jn(l, z0)
    D = 2+core*x*spherical_jn(l, z0, True)/spherical_jn(l, z0)
    initial = np.stack([np.ones(order), D/core**2, np.ones(order), D])

    def shell(u, state):
        eps = (core+(edge-core)*(2*u-1))**2
        e, de, h, dh = state.reshape(4, order)
        q = L/u**2-eps*x**2
        return np.concatenate([eps*de, q*e/eps, dh, q*h])

    sol = solve_ivp(shell, (.5, 1.), initial.ravel(), method="DOP853",
                    dense_output=True, atol=2e-12, rtol=2e-12)
    if not sol.success:
        raise ArithmeticError(sol.message)
    hankel = spherical_jn(l, x)+1j*spherical_yn(l, x)
    deriv = hankel+x*(spherical_jn(l, x, True)+1j*spherical_yn(l, x, True))

    def match(y, dy):
        # Exterior y = psi - a*xi. Its Wronskian with xi is i*x in t.
        return 1j/(y*deriv-dy*hankel)

    E, dE, H, dH = sol.y[:, -1].reshape(4, order)
    parity = (-1.)**(l-1)
    weight = (2*l+1)/L*1j**(l-1)
    a = weight*(1+counter*parity)*match(E, dE)
    b = 1j*weight*(1-counter*parity)*match(H, dH)

    # Radial electric, polar electric and magnetic wave factors.
    radial, tangent, magnetic = np.empty((3, len(t), order), complex)
    outside = t > .5
    if outside.any():
        y, dy, h, _ = sol.sol(t[outside]).reshape(4, order, -1).transpose(0, 2, 1)
        u = t[outside, None]
        eps = (core+(edge-core)*(2*u-1))**2
        radial[outside] = a*y/(eps*(x*u)**2)
        tangent[outside] = a*dy/(x*x*u)
        magnetic[outside] = b*h/(x*u)
    inside = ~outside
    z = core*x*t[inside, None]
    j = spherical_jn(l, z)
    ratio = np.divide(j, z, where=z != 0, out=np.zeros_like(j))
    ratio[z[:, 0] == 0, 0] = 1/3
    radial[inside] = a*ratio/norm
    tangent[inside] = a*(ratio+spherical_jn(l, z, True))/norm
    magnetic[inside] = b*core*j/norm

    X, Y, Z = points.T
    phi = np.arctan2(Y, X)
    c, s = np.cos(phi), np.sin(phi)
    u = np.divide(Z, t*radius_nm, where=t > 0, out=np.ones_like(t))
    rho = np.divide(np.hypot(X, Y), t*radius_nm, where=t > 0, out=np.zeros_like(t))
    # Derivative recurrence avoids dividing by 1-u^2 on the axis.
    p = np.ones_like(radial.real)
    for n in range(2, order+1):
        p[:, n-1] = (2*n-1)*eval_legendre(n-1, u)
        if n > 2:
            p[:, n-1] += p[:, n-3]
    tau = L*eval_legendre(l, u[:, None])-u[:, None]*p
    meridian = pol[0]*c+pol[1]*s
    azimuth = -pol[0]*s+pol[1]*c
    er = meridian*rho*np.sum(L*p*radial, axis=1)
    et = meridian*np.sum(tau*tangent+p*magnetic, axis=1)
    ep = azimuth*np.sum(p*tangent+tau*magnetic, axis=1)
    h = er*rho+et*u
    field = np.column_stack((h*c-ep*s, h*s+ep*c, er*u-et*rho))
    if not np.isfinite(field).all():
        raise ArithmeticError("nonfinite interior field")
    return field
