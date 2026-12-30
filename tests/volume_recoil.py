"""Independent finite-radius tractions for arbitrary off-axis dipoles."""
import numpy as np
from os_photonics.volume_recoil import integrate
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
    out = integrate(**args, points_nm=r, polarization_nm3=4*np.pi*p, spin=spin,
                    counter=.2-.6j, polar=16, azimuth=33)
    np.testing.assert_allclose(out["force_N"], ref["force_N"], rtol=1e-9)
    np.testing.assert_allclose(out["torque_vector_Nm"], ref["torque_Nm"], rtol=1e-9)
    np.testing.assert_allclose(out["net_W"], ref["absorption_nm2"]*1e-15, rtol=1e-9)
    np.testing.assert_allclose(out["modal_torque_Nm"], out["torque_Nm"], rtol=1e-12)
