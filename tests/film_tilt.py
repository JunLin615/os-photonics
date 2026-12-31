"""Tilted optic in the plane of incidence, and general biaxial reciprocity."""
from itertools import product

import numpy as np

from os_photonics.film_tensor import solve


def scattering(film, angle):
    r = solve([film], wavelength_nm=520, angle_deg=angle)
    return np.array(r["S"])@[1, 1j], r


def close(x, y):
    np.testing.assert_allclose(x, y, atol=1e-12, rtol=1e-12)


# Extraordinary TM roots are centered on the sloped index ellipse.
film = dict(n_u=1.5, n_v=1.7, n_z=[2, .05], axis_deg=90, thickness_nm=260, tilt_deg=30)
a = np.deg2rad(film["tilt_deg"])
eu, ez = film["n_u"]**2, complex(*film["n_z"])**2
zz = eu*np.sin(a)**2+ez*np.cos(a)**2
xz = (ez-eu)*np.sin(a)*np.cos(a)
x = .5
q = np.sqrt(eu*ez*(zz-x*x))/zz
slope = -x*xz/zz
y = q/(1-x*x/zz)
air = 1/np.sqrt(1-x*x)
r = (air-y)/(air+y)
phase = np.exp(1j*np.pi*q)
denom = 1-r*r*phase**2
t = (1-r*r)*phase/denom
S, _ = scattering(film, 30)
close(S[1, 1], r*(1-phase**2)/denom)
close(S[3, 1], t*np.exp(1j*np.pi*slope))
close(S[1, 3], t*np.exp(-1j*np.pi*slope))
assert abs(S[1, 3]-S[3, 1]) > .2
print("p front/rear", S[3, 1], S[1, 3])

rotated = dict(film, axis_deg=23, roll_deg=-67)
forward, data = scattering(rotated, 29)
reverse, _ = scattering(rotated, -29)
close(forward, reverse.T)
assert 0 < data["layer_W"][0] < 1
assert abs(forward[3, 0]) > .01
transparent, _ = scattering(dict(rotated, n_z=2), -29)
close(transparent.conj().T@transparent, np.eye(4))

angles = [[22.999, 23.001], [29.999, 30.001], [-67.001, -66.999], [-.002, .001]]


def evaluate(a, t, r, theta):
    return scattering(dict(film, axis_deg=a, tilt_deg=t, roll_deg=r), theta)


center, box = evaluate(*angles)
assert box["resolved"]
for point in product(*angles):
    actual, result = evaluate(*point)
    assert np.all(abs(actual-center) <= np.array(box["radius"]))
    lo, hi = box["layer_range_W"][0]
    assert lo <= result["layer_W"][0] <= hi
print("tilt disk", np.max(box["radius"]))
