"""Offset, lossy, non-radial sphere with a complex analyzer and drive."""
import numpy as np
from os_photonics import session
from os_photonics.site_sensitivity import receiver

case = dict(task="voxeliter", wavelength_nm=501, force_irradiance_W_m2=1032,
            sphere=dict(radius_nm=112, n=1.4, diameter_cells=5, center_nm=[30, -20, 18],
                        linear_correction=True, radial_correction=True),
            polarization=[[.6, 0], [0, .8], [0, 0]], counter=dict(amplitude=[-.2, .3]),
            rtol=1e-12, pair_cache_bytes=1048576)
u = np.ones(3)/np.sqrt(3)
x = np.array([1, -1, 0])/np.sqrt(2)
c = .8*x+.6j*np.cross(u, x)
k = 2*np.pi/case["wavelength_nm"]


def signal(run):
    result = run(case)["result"]
    if result["status"] != "converged":
        raise ArithmeticError(result["status"])
    moments = result["moments"]
    p = np.array([s["moment_nm3"] for s in moments])@np.array([1, 1j])
    points = np.array([s["center_nm"] for s in moments])
    return -1j*k**3*(np.exp(-1j*k*(points@u))@(p@c.conj()))


with session() as run:
    initial = receiver(run, case, direction=u, analyzer=c)
    pts = initial["points_nm"]/112
    n = 1.4+.08*pts[:, 1]+1j*(.02+.01*pts[:, 0])
    g = .4*pts[:, 2]-.7j*pts[:, 1]

    def set_sites(h):
        case["sphere"]["site_indices"] = [
            dict(ijk=ijk, n=[v.real, v.imag])
            for ijk, v in zip(initial["ijk"], n+h*g)][::-1]

    set_sites(0)
    out = receiver(run, case, direction=u, analyzer=c)
    np.testing.assert_allclose(out["S"], signal(run), rtol=0, atol=1e-12)
    set_sites(1e-5)
    plus = signal(run)
    set_sites(-1e-5)
    minus = signal(run)
    np.testing.assert_allclose(out["dS_dn"]@g, (plus-minus)/2e-5, atol=1e-6, rtol=0)
