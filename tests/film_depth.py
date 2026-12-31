"""Analytic thick media and local dissipation in tilted biaxial stacks."""
import json

import numpy as np

from os_photonics.film_tensor import solve


def iso(n, d):
    return dict(n_u=n, n_v=n, n_z=n, thickness_nm=d)


def close(x, y, tol=1e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


drive = [[1, 0], [0, 0], [0, .5], [0, 0]]
depth = [0., 1e-4, .5, .9999, 1.]
n = 1.5+.3j
d = 1e6
opaque = iso([n.real, n.imag], d)
r = solve([opaque], wavelength_nm=600, incident=drive, depth_fractions=depth)
json.dumps(r, allow_nan=False)
assert r["resolved"]
p = r["profiles"][0]
rho = (1-n)/(1+n)
close(np.array(r["outgoing"])@[1, 1j], [rho, 0, rho*.5j, 0])
z = np.array(p["depth_nm"])
left = (1+rho)*np.exp(2j*np.pi*n*z/600)
right = .5j*(1+rho)*np.exp(2j*np.pi*n*(d-z)/600)
close(np.array(p["E"])[:, 1]@[1, 1j], left+right)
close(np.array(p["Z0H"])[:, 0]@[1, 1j], n*(right-left))
close(p["flux_W"], n.real*(abs(left)**2-abs(right)**2))
close(p["loss_W_nm"], 2*np.pi/600*(n*n).imag*abs(left+right)**2)
close(r["layer_W"], [1.25*(1-abs(rho)**2)])
print("opaque", r["layer_W"], p["slice_W"])

glass = iso(1.53, 1e7+91)
phase = np.exp(2j*np.pi*1.53*glass["thickness_nm"]/600)
rho = (1-1.53)/(1+1.53)
trans = (1-rho*rho)*phase/(1-rho*rho*phase**2)
r = solve([glass], wavelength_nm=600)
close(np.array(r["S"])[2, 0]@[1, 1j], trans, 1e-9)
print("glass", np.array(r["S"])[2, 0]@[1, 1j], trans)

film = dict(n_u=[1.6,.2], n_v=[1.4,.1], n_z=[1.8,.04], axis_deg=23,
            tilt_deg=41, roll_deg=-31, thickness_nm=140)
stack = [film, opaque, dict(film, tilt_deg=-12)]
args = dict(wavelength_nm=543, angle_deg=27, exit_n=1.4, incident=drive)
r = solve(stack, **args, depth_fractions=[0, .49999, .5, .50001, 1])
close(solve(stack, **args)["S"], r["S"])
close(r["balance_W"], 0)
for i, p in enumerate(r["profiles"]):
    close(sum(p["slice_W"]), r["layer_W"][i])
    if i:
        for key in ("E", "Z0H"):
            close(r["profiles"][i-1][key][-1][:2], p[key][0][:2])
    if i != 1:
        slope = (p["flux_W"][1]-p["flux_W"][3])/(p["depth_nm"][3]-p["depth_nm"][1])
        close(slope, p["loss_W_nm"][2])
print("biaxial", r["layer_W"], r["balance_W"])

wide = solve([glass], wavelength_nm=[599, 601])
assert not wide["resolved"] and wide["layer_range_W"] == [[0., 1.]]
json.dumps(wide, allow_nan=False)
