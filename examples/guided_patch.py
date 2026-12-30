"""Holdout for rectangular differential paths including lateral truncation."""
from math import pi, sin
import numpy as np
from os_photonics.guided_patch import guided_patch
from guided_inertia import F0, RHO, DAMPING, continuum
from guided_modulation import analytic, E, L, K, CV, ALPHA, HEAT, FORCE

PUMP = [[.09, .44], [.15, .61]]
A = [[.13, .36], [.20, .47]]
B = [[.57, .84], [.38, .92]]
FULL = [[0., 1.], [0., 1.]]


def problem(hz, n, probe, pump=PUMP, **changes):
    def rect(edges):
        return [[x*L for x in r] for r in edges]
    args = dict(size_m=[L]*3, pump_m=rect(pump), probe_m=None if probe is None else rect(probe), heat_W=HEAT,
                force_N=FORCE, conductivity_W_mK=K, capacity_J_m3K=CV, E_Pa=E, nu=0,
                alpha_per_K=ALPHA, density_kg_m3=RHO, mass_per_s=DAMPING, frequency_Hz=hz,
                orders=[n, n])
    return dict(args, **changes)


def response(hz, n, probe, pump=PUMP, **changes):
    return np.array(list(guided_patch(**problem(hz, n, probe, pump, **changes)).values()))


def integrated(hz):
    """Independent oscillatory virtual strain integration, restricted to low orders."""
    t, weights = np.polynomial.legendre.leggauss(48)
    s = (t+1)/2
    w = 2*pi*hz

    def average(n, pair):
        lo, hi = pair
        return (sin(n*pi*hi)-sin(n*pi*lo))/(n*pi*(hi-lo)) if n else 1.

    h = f = 0j
    for i in range(7):
        for j in range(7):
            def factor(rect):
                return average(i, rect[0])*average(j, rect[1])
            v = (1+(i > 0))*(1+(j > 0))*factor(PUMP)*(factor(B)-factor(A))
            if not v:
                continue
            k2 = (i*i+j*j)*(pi/L)**2
            k = np.sqrt(1j*w*CV/K+k2)
            q = np.sqrt((w*w-1j*w*DAMPING)*RHO/E-k2/2)
            temp = HEAT*np.sinh(k*L*s)/(L**2*K*k*np.cosh(k*L))
            h -= ALPHA*L*v*(weights @ (temp*np.cos(q*L*s)))/np.cos(q*L)
            f += 2*FORCE*v*np.tan(q*L)/(E*L**2*q)
    return np.array([h, f, h+f])


def trial():
    for r in (0., .985, 1.015, 1.71, 2.24, 3.07):
        hz = F0*r
        axial = continuum(hz) if hz else analytic(hz)
        np.testing.assert_allclose(response(hz, 6, FULL, FULL), [*axial, sum(axial)],
                                   rtol=1e-9, atol=1e-25)
        def diff(n):
            return response(hz, n, B)-response(hz, n, A)
        np.testing.assert_allclose(diff(6), integrated(hz), rtol=1e-9, atol=1e-25)
        ref = diff(256)
        delta = diff(384)-ref
        ok = abs(delta) <= .001*abs(ref)+1e-23
        print(r, "reference m", ref, "change m", delta, "resolved", ok)
        yield [report(r, n, diff(n)-ref, ref, ok) for n in (8, 16, 32, 64, 128)]


def report(r, n, error, ref, ok):
    passed = ok & (abs(error) <= .01*abs(ref)+1e-22)
    print(r, n, "error m", error, "passes", passed)
    return passed


def controls():
    for changes in (dict(mass_per_s=0), dict(nu=.5), dict(orders=[True, 2]),
                    dict(probe_m=[[0, L], [0, 2*L]])):
        try:
            response(F0, 1, A, **changes)
        except ValueError:
            pass
        else:
            raise AssertionError("unresolved or invalid input accepted")


if __name__ == "__main__":
    controls()
    passed = np.array(list(trial()))
    print("counts", passed.sum(axis=0), passed.all(axis=2).sum(axis=0))
