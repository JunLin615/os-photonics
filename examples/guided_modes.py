"""Separate resonance detuning, modal numerator and remaining modes."""
from cmath import sqrt, sinh, cosh
from math import pi, cos
from scipy.integrate import quad
from os_physics import solve
from os_photonics.guided_adjoint import guided_modulation
from guided_modulation import model, E, L, CV, K, ALPHA, HEAT, FORCE
from guided_inertia import continuum, errors, RHO, F0, DAMPING


def exact(hz):
    # Unit-mass free-front, fixed-back axial cosine, s measured from rear.
    w = 2*pi*hz
    k = sqrt(1j*w*CV/K)
    beta = pi/(2*L)
    amplitude2 = 2/(RHO*L**3)

    def integrand(s):
        temp = HEAT*sinh(k*L*s)/(L**2*K*k*cosh(k*L))
        return temp*cos(pi*s/2)

    average = complex(*(quad(lambda s: getattr(integrand(s), part), 0, 1,
                             epsabs=1e-13, epsrel=1e-12)[0] for part in ("real", "imag")))
    heat = -2*amplitude2*beta*ALPHA*E*L**3*average
    return (2*pi*F0)**2-w**2+1j*w*DAMPING, (heat, 2*FORCE*amplitude2)


def integrate(row, weights):
    def part(p):
        return (HEAT*sum(w*h for w, h in zip(weights, p["heat_per_W"])),
                FORCE*sum(w*f[2] for w, f in zip(weights, p["force_per_N"])))
    return tuple(map(complex, part(row["real"]), part(row["imag"])))


def check(data, frequency, pressure):
    solid = data["structure"]
    materials = [dict(m, rho_kg_m3=RHO) for m in solid["materials"]]
    result = solve(dict(solid, kind="solid_modes", materials=materials, modes=2))
    shape = result["mode_shapes"][0]
    mean = sum(w*shape[i][2] for i, w in zip(data["observe"], data["opd_weights"]))
    diffs = abs(frequency/result["frequency_Hz"][0]-1), abs(pressure/(2*mean**2*FORCE)-1)
    print("Physics", diffs)
    assert max(diffs) < 1e-8


def study(n):
    data = model(n)
    result = guided_modulation(**data, frequencies_Hz=[.9*F0, F0, 1.1*F0], capacity="consistent",
                               inertia=dict(density_kg_m3=[RHO], mass_per_s=DAMPING,
                                            stiffness_s=0), first_mode=True)
    for row in result["rows"]:
        hz = row["frequency_Hz"]
        modal = row["first_mode"]
        raw = integrate(row, data["opd_weights"])
        term = integrate(modal, data["opd_weights"])
        d = complex(*modal["denominator_per_s2"])
        num = [x*d for x in term]
        if n == 2:
            check(data, modal["natural_Hz"], num[1])
        analytic_d, analytic_num = exact(hz)
        def replace(values):
            return tuple(v-t+x/analytic_d for v, t, x in zip(raw, term, values))
        ref = continuum(hz)
        residuals = [errors(y, ref) for y in (raw, replace(num), replace(analytic_num))]
        print(n, hz/F0, modal["natural_Hz"]/F0-1, errors(num, analytic_num), residuals)
        yield residuals


if __name__ == "__main__":
    for n in (2, 4, 8):
        passes = [[sum(v <= .05 for v in axis) for axis in zip(*rows)]
                  for rows in zip(*study(n))]
        print(n, passes)
        assert passes == {2: [[0]*3, [0]*3, [2, 3, 3]],
                          4: [[1]*3, [1, 3, 3], [3]*3],
                          8: [[2]*3, [3]*3, [3]*3]}[n]
