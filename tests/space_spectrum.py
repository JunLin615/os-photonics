"""Vacuum slab, two-sided heating, analytic delay, pixel and coverage controls."""
from copy import deepcopy
import json

import numpy as np
from os_photonics import space_spectrum as cam, space_coated

# Independent Airy sum. A coherent equal pair probes the off-diagonal heat term.
n = 1.67+.11j
wave = 600.
h = 160.
a = (1-n)/(1+n)
p = np.exp(2j*np.pi*n*h/wave)
r = a*(1-p*p)/(1-a*a*p*p)
t = p*(1-a*a)/(1-a*a*p*p)
row = dict(wavelength_nm=wave, slope_xy=[0., 0.], thickness_nm=[h], nk=[[n.real, n.imag]])
data = cam.response(**row)
S = np.asarray(data["S_sp"])@[1, 1j]
Q = np.asarray(data["absorption_sp_layer"])@[1, 1j]
np.testing.assert_allclose(S, [[[r, t], [t, r]]]*2, atol=1e-14)
np.testing.assert_allclose(Q.sum((1, 2, 3)), 2*(1-abs(r+t)**2), atol=1e-14)
# Split without changing physical material. Verify layer flux by direct standing waves.
split = cam.response(**dict(row, thickness_nm=[60., 100.], nk=row["nk"]*2))
loss = np.asarray(split["absorption_sp_layer"])@[1, 1j]
def flux(z):
    f = (1+a)*np.exp(2j*np.pi*n*z/wave)/(1-a*a*p*p)
    b = -a*(1+a)*np.exp(2j*np.pi*n*(2*h-z)/wave)/(1-a*a*p*p)
    return ((f+b).conjugate()*n*(f-b)).real
expected = [flux(0)-flux(60), flux(60)-flux(h)]
np.testing.assert_allclose(loss[0, :, 0, 0], expected, atol=1e-14)
print("Airy layer fractions", expected)

# Matched dispersive slab at normal incidence, n_group = n - lambda dn/dlambda.
delay = cam.response(**dict(row, nk=[[1., 0.]], dnk_per_nm=[[-.001, 0.]]))["delay_sp_s"]
np.testing.assert_allclose(delay, 1.6*h/(cam.C*1e6), rtol=1e-9, atol=0)
# Exactly two ticks of delay through the face plus two ticks in each vacuum gap.
job = space_coated.spectral_example()
single = deepcopy(job)
single.update(steps=10, dt_s=500/(cam.C*1e6), sensor_z_nm=2000., pitch_nm=1000.)
single["faces"] = [dict(z_nm=1000., slope_xy=[0., 0.], center_xy_nm=[0., 0.],
                        radius_nm=1.e4, thickness_nm=[1000.],
                        table=[dict(wavelength_nm=600., nk=[[1., 0.]], delay_sp_s=[2*single["dt_s"]]*2)])]
pulse = np.zeros((1, 3, 5, 2), complex)
pulse[:] = [1., 1j]
single["lines"] = [dict(wavelength_nm=600., drive_sqrt_J=cam._pairs(pulse), responsivity_A_W=.5)]
d = cam.solve(**single)
np.testing.assert_allclose(d["lines"][0]["sensor_tick_J"], 30*np.eye(10)[6], atol=1e-14)
np.testing.assert_allclose(d["readout"]["photo_C"], [[1.17, 0.]], atol=1e-14)

saved = deepcopy(job)
out = space_coated.spectrum(**job)
assert out["status"] == "solved" and job == saved
json.dumps(out, allow_nan=False)
for line in out["lines"]:
    assert abs(line["residual_J"]) < 1e-25
    print(line["wavelength_nm"], line["film_J"], line["sensor_J"], line["residual_J"])
print(out["readout"])
for f in job["faces"]:
    f["table"] = [dict(wavelength_nm=item["wavelength_nm"], **cam.response(
        slope_xy=f["slope_xy"], thickness_nm=f["thickness_nm"], **item)) for item in f["table"]]
replay = cam.solve(**json.loads(json.dumps(job)), fields=True)
for line in replay["lines"]:
    u = np.asarray(line.pop("arrival_sqrt_J"))@[1, 1j]
    np.testing.assert_allclose((abs(u)**2).sum((1, 2, 3)), line["sensor_tick_J"], atol=1e-28)
    heat = np.asarray(line.pop("layer_tick_J")).sum(0)
    for face, layer in zip(line["faces"], heat):
        np.testing.assert_allclose(np.asarray(face["layer_cell_J"]).sum((1, 2)), layer, atol=1e-28)
assert replay == out
invalid = deepcopy(job)
invalid["faces"][0]["table"][0]["absorption_sp_layer"][0][0][0][1][0] += .1
try:
    cam.solve(**invalid)
    raise AssertionError("non-Hermitian heat accepted")
except ValueError as exc:
    assert "passive" in str(exc)
job["faces"][0]["table"].pop()
job["faces"][1]["radius_nm"] = 700.
job["pixel"]["center_xy_nm"] = [3000., 0.]
bad = cam.solve(**dict(job, steps=12))
assert "readout" not in bad and bad["lines"][1]["missing_faces"] == [0]
assert set(bad["flags"]) == {"missing_frequency", "not_caught_by_end",
                             "unresolved_crop", "unresolved_pixel_window"}
print(bad["flags"])
