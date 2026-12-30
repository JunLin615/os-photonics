"""Check complex phase, order reversal and coherent field variation."""
import numpy as np
from os_photonics.ball_contrast import contrast

args = dict(points_nm=[[1, 0, 0], [0, 1, 0]], weights_nm3=[3, 4], radius_nm=1,
            wavevectors_per_nm=[[np.pi/2, 0, 0], [0, 0, 0]])
a, b = [2, 2j], [1, 2j]
x, y = [[1, 0, 0], [0, 2, 0]], [[1, 0, 0], [0, 1, 0]]


def evaluate(a, b, x, y, degree=None):
    return contrast(**args, material=a, background=b, field=x, reference_field=y, degree=degree)


p = evaluate(a, b, x, y)
np.testing.assert_allclose(p*4*np.pi, [[-3j, -4+8j, 0], [3, -4+8j, 0]], atol=1e-14)
np.testing.assert_allclose(p, -evaluate(b, a, y, x))
for degree in (None, 0):
    np.testing.assert_array_equal(evaluate(a, a, x, x, degree), 0)
with np.testing.assert_raises(ValueError):
    evaluate(a, b, x[:1], y)

# Recover the complex standing Mie background from its volume polarization.
from os_photonics import solve
from os_photonics.graded_sensitivity import quadrature
from os_photonics.graded_interior import electric

radius = 142.08
k = 2*np.pi/532
q, w = quadrature(radius, 9, 15, 31)
n = 1.5+.01j
e = electric(points_nm=q, wavelength_nm=532, radius_nm=radius,
             core=n, edge=n, jones=np.array([1, 1j])/np.sqrt(2), counter=1j)
angles = [0, 33, 90, 153, 180]
out = solve(dict(task="mie", wavelength_nm=532, radius_nm=radius, n=[1.5, .01],
                 max_order=12, force_irradiance_W_m2=1000, counter=dict(amplitude=[0, 1]),
                 angles_deg=angles))["result"]["standing"]
s = np.array([[complex(*v["S2"]), 1j*complex(*v["S1"])] for v in out["angular"]])
theta = np.deg2rad(angles)
for phi in (0, .73):
    rays = np.column_stack([np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi), np.cos(theta)])
    az = np.array([-np.sin(phi), np.cos(phi), 0])
    p = contrast(points_nm=q, weights_nm3=w, radius_nm=radius, wavevectors_per_nm=k*rays,
                 material=np.full(len(q), n*n), background=np.ones(len(q)),
                 field=e, reference_field=e)
    f = k*k*np.column_stack([np.sum(np.cross(az, rays)*p, axis=1), p@az])
    np.testing.assert_allclose(f, 1j*np.exp(1j*phi)*s/(k*np.sqrt(2)), atol=1e-8, rtol=1e-10)
