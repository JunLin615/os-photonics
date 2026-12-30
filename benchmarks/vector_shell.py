"""Non-axisymmetric shell validation, #1110 comment 8224715910."""
import numpy as np
from os_photonics import solve
from os_photonics.vector_shell import solve as shell
from os_photonics.graded_sidebands import derivative
from radial_reference import reference

N = 1.5+.01j
R = 142.08
OMEGA = 2*np.pi*299792458/532e-9
CAP = np.array([1e-28, 1e-33, 1e-18, 1e-20])
BASE = dict(radius_nm=R, wavelength_nm=532, counter=1j, spin=1, core=N)
COARSE = dict(order=8, radial=10, polar=16, azimuth=33)
FINE = dict(order=10, radial=14, polar=22, azimuth=45)


def ramp(r):
    return np.maximum(0, 2*r-1)


def material(p, d, j):
    return N+d*ramp(np.linalg.norm(p, axis=-1))*((p[..., 0]+1j*p[..., 1])**j).real


def run(d, j, grid=FINE):
    return shell(**BASE, **grid, irradiance_W_m2=1000, shell_index=lambda p: material(p, d, j))


def values(row):
    return np.array([row[k] for k in ("axial_N", "torque_Nm", "net_W")])


def compare(d, j):
    a, b = run(d, j, COARSE), run(d, j)
    powers = b["power_W"]
    delta = np.r_[abs(values(a)-values(b)), np.linalg.norm(np.pad(a["power_W"], 2)-powers, 1)]
    closure = max(abs(r["heat_W"]-r["net_W"]) for r in (a, b))
    print(j, d, "force torque net", values(b), "other W", powers[b["m"] != 1].sum(),
          "iterations", b["iterations"], "shift", delta, "heat gap", closure,
          "resolved", np.all(delta <= CAP) and closure <= 1e-18, flush=True)
    if j == 0:
        ref = reference(532, R, d, mean=N+d*17/32, order=16)
        heat = ref["absorption"]*1e-15
        error = abs(values(b)-[ref["force"], heat/OMEGA, heat])
        print("radial reference errors", error)
        if not np.all(error <= CAP[:3]):
            raise ArithmeticError("radial comparison failed")


def slopes():
    m, _, w, target = derivative(**BASE, edge=N, harmonics=[1, 3], radial=9, polar=12,
                                  azimuth=25, outgoing=22, radial_profile=ramp)
    for j in (1, 3):
        h = .0001
        difference = (run(h, j)["far_nm"]-run(-h, j)["far_nm"])/(2*h)
        select = abs(m-1) == j
        actual = np.fft.fft(difference, axis=1)[:, m[select]]/difference.shape[1]

        def power(f):
            return w@np.sum(abs(f)**2, axis=-1)

        error = np.sqrt(power(actual-target[:, select])/power(target[:, select]))
        print(j, "m", m[select], "relative slopes", error, "pass", error <= 1e-4)


if __name__ == "__main__":
    mie = solve(dict(task="mie", radius_nm=R, n=[1.5, .01], wavelength_nm=532,
                     force_irradiance_W_m2=1000, counter=dict(amplitude=[0, 1]),
                     max_order=12))["result"]["standing"]
    heat = mie["absorption_nm2"]*1e-15
    error = abs(values(run(0, 0))-[mie["longitudinal_N"], heat/OMEGA, heat])
    print("Mie errors", error)
    if not np.all(error <= CAP[:3]):
        raise ArithmeticError("Mie comparison failed")
    compare(0, 0)
    compare(.001, 0)
    for j in (1, 3):
        for d in (-.003, .003):
            compare(d, j)
    slopes()
