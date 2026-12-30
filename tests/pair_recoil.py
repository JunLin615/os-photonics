"""Analytic pair kernel, including co-location and a translated origin."""
import numpy as np
from os_photonics.pair_recoil import integrate
from os_photonics.vacuum_stress import integrate as stress

r = np.array([[23., -5., -9.], [-8., 19., 13.]])
p = np.array([[120+37j, -13+57j, 40j], [9-15j, 18j, 47+53j]])
moments = [dict(center_nm=x.tolist(), moment_nm3=np.stack([v.real, v.imag], axis=1).tolist())
           for x, v in zip(r, p)]
for spin in (-1, 1):
    args = dict(wavelength_nm=532, irradiance_W_m2=1000)
    ref = stress(**args, moments=moments, direction=[0, 0, 1], polarization=[1, 0, 0],
                 jones=np.diag([1, spin])/np.sqrt(2), nodes=28, source="synthetic",
                 counter=[.2, -.6], surface_nm=120, object_nm=40)
    args.update(counter=.2-.6j, spin=spin)
    out = integrate(points_nm=r, polarization_nm3=4*np.pi*p, **args)
    np.testing.assert_allclose(out["force_N"], ref["force_N"], rtol=1e-9)
    np.testing.assert_allclose(out["torque_vector_Nm"], ref["torque_Nm"], rtol=1e-9)
    np.testing.assert_allclose(out["net_W"], ref["absorption_nm2"]*1e-15, rtol=1e-9)
    shift = np.array([70., -43., 0.])
    moved = integrate(points_nm=np.vstack([r, r])+shift, polarization_nm3=2*np.pi*np.vstack([p, p]), **args)
    for key in ("force_N", "scattering_W", "net_W"):
        np.testing.assert_allclose(moved[key], out[key], rtol=1e-12)
    np.testing.assert_allclose(moved["torque_vector_Nm"], out["torque_vector_Nm"]+
                               np.cross(shift*1e-9, out["force_N"]), rtol=1e-12)

# Large arbitrary moments make the pair terms visible beyond extinction.
from os_photonics.volume_recoil import integrate as angular

rng = np.random.default_rng(311)
r = rng.normal(size=(11, 3))*75
p = (rng.normal(size=r.shape)+1j*rng.normal(size=r.shape))*1e7
case = dict(points_nm=r, polarization_nm3=p, wavelength_nm=488,
            irradiance_W_m2=1000, counter=-.4+.7j, spin=-1)
exact = integrate(**case)
direct = angular(**case, polar=25, azimuth=51)
for k in ("force_N", "torque_vector_Nm", "net_W"):
    np.testing.assert_allclose(exact[k], direct[k], rtol=2e-12)
np.testing.assert_allclose(exact["scattering_W"], sum(direct["power_W"]), rtol=1e-13)

response = integrate(**case, axial_gradient=True)
for delta in (1., 1j):
    change = delta*rng.normal(size=p.shape)*1e5
    plus, minus = [integrate(**dict(case, polarization_nm3=p+sign*change))["force_N"][2]
                   for sign in (1, -1)]
    slope = np.vdot(response["gradient_N_nm3"], change).real
    np.testing.assert_allclose((plus-minus)/2, slope, rtol=1e-10)
    assert abs((plus+minus)/2-exact["force_N"][2]) <= response["quadratic_N_nm6"]*np.linalg.norm(change)**2

response = integrate(**case, flux_gradients=True)
for delta in (1., 1j):
    change = delta*rng.normal(size=p.shape)*1e5
    plus, minus = [angular(**dict(case, polarization_nm3=p+sign*change), polar=25, azimuth=51)
                   for sign in (1, -1)]
    for key, central in [
            ("gradient_W_nm3", (plus["net_W"]-minus["net_W"])/2),
            ("gradient_Nm_nm3", (plus["modal_torque_Nm"]-minus["modal_torque_Nm"])/2)]:
        np.testing.assert_allclose(central, np.vdot(response[key], change).real, rtol=1e-10)
