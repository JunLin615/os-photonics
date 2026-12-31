"""Independent scalar scattering, rotated Airy, disks and synthetic witness transfer."""
from itertools import product
import json

import numpy as np

from os_photonics import solve as scalar
from os_photonics.film_tensor import solve, transfer
from os_photonics.film_instrument import calibrate


def matrix(result):
    return np.array(result["S"])@[1, 1j]


def iso(n, d):
    return dict(n_u=n, n_v=n, n_z=n, thickness_nm=d)


def close(a, b):
    np.testing.assert_allclose(a, b, atol=1e-11, rtol=1e-11)


incident = [[.2, -.4], [0, 0], [.1, .7], [0, 0]]
glass = iso(1.52, 710)
stack = [iso([1.7, .2], 35), glass, iso([1.9, .1], 88)]
for k, pol in enumerate("sp"):
    spec = dict(task="filmports", polarization=pol, angle_deg=40, wavelength_nm=615,
                substrate_n=1.4, incident=incident[::2],
                layers=[dict(n=l["n_u"], thickness_nm=l["thickness_nm"]) for l in stack])
    ref = scalar(spec)["result"]
    actual = solve(stack, wavelength_nm=615, angle_deg=40, exit_n=1.4,
                   incident=np.roll(incident, k, axis=0))
    close(matrix(actual)[k::2, k::2], matrix(ref))
    close(actual["layer_W"], ref["layer_W_m"])
    close(actual["balance_W"], 0)

film = dict(n_u=2, n_v=1.5, n_z=1.6, axis_deg=45, thickness_nm=90, group="A")


def airy(n):
    r = (1-n)/(1+n)
    z = np.exp(2j*np.pi*n*90/600)
    return (1-r*r)*z/(1-r*r*z*z)


t = matrix(solve([film], wavelength_nm=600))[2:, 0]
close(t, [(airy(2)+airy(1.5))/2, (airy(2)-airy(1.5))/2])
rear = dict(film, axis_deg=12, n_u=[1.8, .01])
bands = [[599.99, 600.01], [14.999, 15.001], [89.999, 90.001], [44.999, 45.001]]


def case(w, a, d, axis, err):
    return solve([dict(film, thickness_nm=d, axis_deg=axis, index_error=err),
                  glass, rear], wavelength_nm=w, angle_deg=a, incident=incident)


box = case(*bands, .00001)
assert box["resolved"] and min(box["layer_W"]) > -1e-12
for point in product(*bands):
    result = case(*point, 0)
    for x, (lo, hi) in zip(result["layer_W"], box["layer_range_W"]):
        assert lo-1e-12 <= x <= hi+1e-12
    delta = abs(matrix(result)-matrix(box))
    assert (delta <= np.array(box["radius"])).all()
print("max disk", np.max(box["radius"]), "heat", box["layer_W"])

rows = []
for i, (s, p) in enumerate([(0, 0), (1, 0), (0, 1), (1, 1), (1, 1j)]):
    ray = dict(wavelength_nm=600, angle_deg=0, sp_sqrt_W=[[s, 0], [p.real, p.imag]])
    rows.append(dict(id=str(i), split="fit", kind="synthetic", current_A=abs(p)**2,
                     sigma_A=1e-6, rays=[ray]))
model = calibrate(wavelengths_nm=[600], angles_deg=[0], port="transmission",
                  source="synthetic crossed", observations=rows)
state = dict(wavelength_nm=600, angle_deg=0, layers=[film],
             incident=[[1, 0], [0, 0], [0, 0], [0, 0]])
witness = dict(id="test", split="witness", kind="synthetic", source="Airy",
               current_A=abs(t[1])**2, states=[state])
part = dict(witness, id="part", split="product", current_A=0,
            states=[dict(state, layers=[film, glass, rear], incident=incident),
                    dict(state, layers=[film, glass, rear], incident=incident[::-1])])
missing = dict(part, id="unknown", current_A=None, states=[dict(state, wavelength_nm=610)])
result = transfer(model, {"a": {"A": {}}, "b": {"A": {"scale": 1.1}}},
                  [witness, part, missing], witness_limit_A=1e-7)
reports = json.loads(json.dumps(result, allow_nan=False))["reports"]
assert reports["a"]["witness_status"] == "retained"
assert reports["b"]["witness_status"] == "excluded"
assert reports["a"]["predictions"][1]["residual_A"] > .01
assert reports["a"]["predictions"][2]["current_A"] is None
print(reports["a"]["predictions"])
