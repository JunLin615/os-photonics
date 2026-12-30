"""Independent synthetic reference for #903. Requires NumPy and SciPy."""
from math import pi
import numpy as np
from numpy.polynomial import Legendre
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn, spherical_yn


def reference(wavelength_nm, radius_nm, gradient, counter=1j, order=12, tol=2e-12,
              angles_deg=(0, 90, 180), mean=1.5+.01j):
    """Fixed half-core model, vacuum, lab x, +z irradiance 1000 W/m²."""
    k = 2*pi/wavelength_nm
    x = k*radius_nm
    if not (0.5 <= x <= 3 and radius_nm > 0 and abs(gradient) <= .1
            and isinstance(order, int) and 1 <= order <= 16 and 1e-13 <= tol <= 1e-6
            and np.isfinite(counter) and 1 <= mean.real <= 2 and 0 <= mean.imag <= .2):
        raise ValueError("Outside reference study domain")
    core = mean - gradient*17/32
    l = np.arange(1, order+1)

    # Use ordinary radius t=r/R. Match y and its weighted t derivative.
    # Start exactly at t=1/2, normalizing each regular solution separately.
    z = core*x/2
    log_derivative = 2 + core*x*spherical_jn(l, z, True)/spherical_jn(l, z)
    initial = np.stack((np.ones(order), log_derivative/core**2,
                        np.ones(order), log_derivative))

    def shell(t, state):
        eps = (core + gradient*(2*t-1))**2
        q = l*(l+1)/t**2 - eps*x*x
        e, de, m, dm = state.reshape(4, order)
        return np.concatenate((eps*de, q*e/eps, dm, q*m))

    sol = solve_ivp(shell, (.5, 1.), initial.ravel(), method="DOP853",
                    rtol=tol, atol=tol)
    if not sol.success:
        raise ArithmeticError(sol.message)
    e, de, m, dm = sol.y[:, -1].reshape(4, order)

    def determinant(fn, y, dy):
        return (dy-y)*fn(l, x) - y*x*fn(l, x, True)

    def outgoing(y, dy):
        j = determinant(spherical_jn, y, dy)
        return j/(j + 1j*determinant(spherical_yn, y, dy))

    a, b = outgoing(e, de), outgoing(m, dm)
    # Single-beam angular polynomials. Rotate the second beam in real
    # space about x. The meridional component changes basis sign.
    mu = Legendre([0, 1])
    u, v = Legendre([0]), Legendre([0])
    for n, an, bn in zip(l.tolist(), a, b):
        p = Legendre.basis(n)
        s = p.deriv()
        t = n*(n+1)*p - mu*s
        w = (2*n+1)/(n*(n+1))
        u += (s*an + t*bn)*w
        v += (t*an + s*bn)*w
    s1 = u + u(-mu)*counter
    s2 = v - v(-mu)*counter
    ext = 4*pi/k**2*np.array([s1(1).real, (np.conj(counter)*s1(-1)).real])
    # Integrate polynomial intensity by Legendre orthogonality.
    density = (s1*Legendre(s1.coef.conj()) + s2*Legendre(s2.coef.conj()))*(pi/k**2)
    first = 2*(mu*density).coef[0].real
    angles = np.asarray(angles_deg, dtype=float)
    if angles.ndim != 1 or not np.all((angles >= 0) & (angles <= 180)):
        raise ValueError("expected polar angles from 0 to 180 degrees")
    cosines = np.cos(np.deg2rad(angles))
    cosines[angles == 90] = 0
    return dict(amplitude=np.array([s1(cosines), s2(cosines)]).T,
                ext=ext, first=first, absorption=ext.sum()-2*density.coef[0].real,
                force=(ext[0]-ext[1]-first)*1e-15/299792458)


def request(wavelength_nm, radius_nm, d):
    start = [1.5-d*17/32, .01]
    end = [1.5+d*15/32, .01]
    return dict(task="radialsphere", wavelength_nm=wavelength_nm, source="synthetic",
                layers=[dict(outer_nm=radius_nm/2, n=start),
                        dict(outer_nm=radius_nm, n=start, outer_n=end)],
                steps=256, max_order=12, force_irradiance_W_m2=1000,
                counter=dict(amplitude=[0, 1]))


def compare(wave):
    from os_photonics import solve
    cases = [(dr, d) for dr in (-.02, 0, .02) for d in (-.001, 0, .001)]
    results = solve([request(wave, 142.08+dr, d) for dr, d in cases])
    grid = {key: item["result"]["standing"] for key, item in zip(cases, results)}
    references = {}
    for d in (-.001, .001):
        references[d] = ref = reference(wave, 142.08, d)
        js = grid[0, d]
        amplitude = np.array([[complex(*row[key]) for key in ("S1", "S2")]
                              for row in js["angular"]])
        errors = [np.max(abs(amplitude-ref["amplitude"])),
                  np.max(abs(js["extinction_by_wave_nm2"]-ref["ext"])),
                  abs(js["scattered_first_nm2"]-ref["first"]),
                  abs(js["absorption_nm2"]-ref["absorption"]),
                  abs(js["longitudinal_N"]-ref["force"])]
        print(wave, d, "reference N", ref["force"], "errors", *errors)
        if not np.all(np.array(errors) <= [1e-7, .01, .01, .01, 1e-28]):
            raise ArithmeticError("Reference comparison failed")
    ref = references[.001]  # Fixed synthetic observation for the inverse challenge.
    return {key: (float(js["longitudinal_N"]-ref["force"]),
                  float(abs(complex(*js["angular"][1]["S1"])-ref["amplitude"][1, 0])))
            for key, js in grid.items()}


if __name__ == "__main__":
    training = compare(532)
    held = compare(633)
    print("dR_nm d training_delta_N training_abs_S1_error held_delta_N train_F train_both held_F")
    for (dr, d), (df, ds) in training.items():
        dh = held[dr, d][0]
        ok = abs(df) <= 3e-22
        print(dr, d, df, ds, dh, ok, ok and ds <= 1e-4, abs(dh) <= 3e-22)
