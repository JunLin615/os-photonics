"""Synthetic #903 graded spin trial. Use an installed package and SciPy."""
import numpy as np
from os_photonics import session
from os_photonics.vacuum_stress import integrate, azimuthal_recoil
from os_photonics.cylindrical_recoil import amplitudes
from radial_reference import request, reference

R = 142.08
OMEGA = 2*np.pi*299792458/532e-9
LIGHT = dict(wavelength_nm=532, irradiance_W_m2=1000)


def target(run, d):
    area = [reference(532, R, d, order=n)["absorption"] for n in (12, 16)]
    js = run(request(532, R, d))["result"]
    area.append(sum(js["layer_absorption_nm2"]))
    torque = np.asarray(area)*1e-15/OMEGA
    print("gradient", d, "reference Nm (12,16,volume)", *torque)
    if not np.ptp(torque) <= 1e-33:
        raise ArithmeticError("reference disagreement")
    return torque[1]


def geometry(cells):
    return dict(task="voxeliter", wavelength_nm=532, force_irradiance_W_m2=1000,
                counter=dict(amplitude=[0, 1]), max_cells=512, pair_cache_bytes=1048576,
                sphere=dict(radius_nm=R, diameter_cells=cells, match_sixth=True, n=[1.5, .01]))


def index(r, d):
    return [1.5+d*(max(0, 2*np.linalg.norm(r)/R-1)-17/32), .01]


def drive(run, case, diagonal):
    z = np.ones(3)/np.sqrt(3) if diagonal else np.array([0., 0., 1.])
    x = np.array([1., -1., 0.])/np.sqrt(2) if diagonal else np.array([1., 0., 0.])
    pol = np.column_stack([x, np.cross(z, x)])/np.sqrt(2)
    out = run(dict(case, direction=z.tolist(), polarization=pol.tolist()))["result"]
    if out["status"] != "converged":
        raise ArithmeticError(out["status"])
    return out, z, x


def compare(run, d, cells, diagonal, sites, ref):
    case = geometry(cells)
    case["sphere"]["site_indices"] = [
        dict(ijk=s["ijk"], n=index(s["center_nm"], d)) for s in sites]
    out, z, x = drive(run, case, diagonal)
    return observables(out, z, x, d, cells, diagonal, ref)


def observables(out, z, x, d, cells, diagonal, ref):
    source = dict(moments=out["moments"], direction=z)
    stress = integrate(**source, **LIGHT, source="synthetic", object_nm=R, surface_nm=2.2*R,
                       counter=[0, 1], nodes=40, polarization=x,
                       jones=np.eye(2)/np.sqrt(2))
    torque = z@stress["torque_Nm"]
    own = out["absorption_nm2"]*1e-15/OMEGA
    fft = azimuthal_recoil(**source, **LIGHT, spin=1, nodes=16, azimuths=41)
    m, _, w, field = amplitudes(**source, wavelength_nm=532, nodes=20, cutoff=20)
    power = (w@np.sum(abs(field)**2, axis=2))*1e-15
    delta = np.linalg.norm(power-np.array(fft["scattering_nm2"])*1e-15, ord=1)
    closure = own+(1-m)@power/OMEGA-torque
    if not (delta <= 1e-22 and abs(closure) <= 1e-33):
        raise ArithmeticError((delta, closure))
    other = sum(power[m != 1])
    print(d, diagonal, cells, torque, torque-ref, torque-own, other, delta, closure)
    return np.array([abs(torque-ref), abs(torque-own), other])


if __name__ == "__main__":
    with session() as run:
        grids = {n: drive(run, geometry(n), False)[0]["moments"] for n in (6, 7, 8)}
        print("d diagonal cells stress_Nm vs_ref_Nm vs_own_Nm other_W FFT_L1_W closure_Nm")
        for d in (-.001, .001):
            ref = target(run, d)
            for diagonal in (False, True):
                rows = np.array([compare(run, d, n, diagonal, sites, ref)
                                 for n, sites in grids.items()])
                print("pass counts", (rows <= [1e-32, 1e-32, 1e-17]).sum(axis=0),
                      "strict decreases", (np.diff(rows, axis=0) < 0).sum(axis=0))
