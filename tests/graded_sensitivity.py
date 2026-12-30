"""Reciprocal gradient in vacuum and for a lossy radial perturbation."""
import numpy as np
from os_photonics import solve
from os_photonics.graded_sensitivity import quadrature, kernel

R = 142.08
k = 2*np.pi/532
q, w = quadrature(R, 8, 10, 17)
np.testing.assert_allclose(sum(w), 4*np.pi*R**3/3, rtol=1e-13)
pol = np.array([.6, .8j])
u = np.ones(3)/np.sqrt(3)
a = np.array([1., -1., 0.])/np.sqrt(2)
c = .8*a+.6j*np.cross(u, a)
counter = .2-.4j
args = dict(points_nm=q, wavelength_nm=532, radius_nm=R, counter=counter)
vacuum = kernel(**args, core=1, edge=1, direction=u, analyzer=c, jones=pol, order=16)
phase = np.exp(1j*k*q[:, 2])
expected = (-1j*k**3/(4*np.pi))*(c[:2].conj()@pol)*np.exp(-1j*k*(q@u))*(phase+counter*phase.conj())
np.testing.assert_allclose(vacuum, expected, rtol=1e-11, atol=1e-20)

theta = np.deg2rad(45)
s, t = np.sin(theta), np.cos(theta)
core, edge = 1.35+.03j, 1.63+.05j
g = np.maximum(0, 2*np.linalg.norm(q, axis=1)/R-1)
slope = kernel(**args, core=core, edge=edge, direction=[s, 0, t], analyzer=[t, 0, -s])
predicted = slope@(w*2j*g*(core+(edge-core)*g))


def receiver(h):
    query = dict(task="radialsphere", wavelength_nm=532, source="synthetic",
                 layers=[dict(outer_nm=R/2, n=[core.real, core.imag]),
                         dict(outer_nm=R, n=[core.real, core.imag],
                              outer_n=[edge.real, edge.imag+h])],
                 steps=256, max_order=12, force_irradiance_W_m2=1000, angles_deg=[45],
                 counter=dict(amplitude=[counter.real, counter.imag]))
    return complex(*solve(query)["result"]["standing"]["angular"][0]["S2"])


np.testing.assert_allclose(predicted, (receiver(1e-5)-receiver(-1e-5))/2e-5,
                           rtol=0, atol=1e-7)
