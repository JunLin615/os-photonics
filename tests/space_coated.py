"""Synthetic read-only OS Optics, film phases, angular timing, work and crop guards."""
from copy import deepcopy
import json
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from os_optics import builders
from os_photonics import space_coated as cam

# At the quarter-wave wavelength a geometric-mean layer cancels both reflections.
for n, m in [(1., 1.5), (1.5, 1.)]:
    film = np.sqrt(n*m)
    r, t = cam._films(n, m, [dict(n=film, thickness_nm=150/film)], 0., 600.)
    np.testing.assert_allclose(r, 0., atol=1e-15)
    np.testing.assert_allclose(t, 1j, atol=1e-15)

# First temporal moment (complex amplitude) gives exact DC group delay.
zero = np.zeros((1, 2, 2), complex)
link = cam._Flight(3., "air", SimpleNamespace(n=1., n_group=1.), np.array([[0., 600.**2]]),
                   1000., 1.3/cam.paths.C)
trace = []
for i in range(100):
    trace.append(np.fft.fft(link.receive(i, zero)[0, :, 0]))
    link.advance(i, np.eye(2, dtype=complex)[None] if not i else zero)
delay = np.arange(100)@trace/np.sum(trace, axis=0)
np.testing.assert_allclose(delay, np.array([1., 1.25])*3/1.3, atol=1e-14)
print("ticks", delay)

job = cam.example()
saved = deepcopy(job)
out = cam.solve(**job)
assert job == saved and out["status"] == "solved"
json.dumps(out, allow_nan=False)
h = out["history"]
D = sum(row["damping_J"] for row in h)
B = sum(row["bath_J"] for row in h)
P = sum(row["piston_work_J"] for row in h)
W = sum(row["pressure_work_J"] for row in h)
H = sum(row["bending_work_J"] for row in h)
M = h[-1]["mechanical_J"]
T = np.sum(h[-1]["excess_K"])*job["plate"]["cell_J_K"]
np.testing.assert_allclose(D+M, H+W, rtol=1e-12)
np.testing.assert_allclose(T+B+D+M+P+out["escape_J"]+out["flight_J"], out["source_J"], rtol=1e-12)
np.testing.assert_allclose(out["readout"]["active_J"]*.5, np.sum(out["readout"]["photo_C"]))
assert abs(out["residual_J"]) < 1e-25 and W != 0 and P > 0
print(out["absorbed_J"], out["escape_J"], P, W, out["residual_J"], out["readout"]["above"])

# Independent offset rectangle integral for unequal cells.
pixel = dict(shape_yx=[1, 1], pitch_xy_nm=[2., 1.], width_xy_nm=[1., .5], center_xy_nm=[.25, 0.])
sample = dict(charge_C=[[1.]], sigma_C=[[.1]], temperature_K=[[300.]], tripped=[[True]])
result = cam._pixels(np.array([[1., 3.]]), np.array([[300., 304.]]), 1., pixel,
                     dict(samples=[sample], slope_C_K=[[0.]], confidence=.95), .5)
np.testing.assert_allclose(result["active_J"], 1.25)
np.testing.assert_allclose(result["read_K"], [[303.]])

late = cam.solve(**dict(job, steps=12, piston_nm=job["piston_nm"][:13]))
assert late["status"] == "not_caught_by_end" and "readout" not in late
bad = cam.solve(**dict(job, pixel=dict(job["pixel"], center_xy_nm=[1900., 0.])))
assert bad["status"] == "unresolved_pixel_window" and "readout" not in bad
original = cam._films
def faulty(*args):
    r, t = original(*args)
    return r, t*1.01
with patch.object(cam, "_films", faulty):
    gain = cam.solve(**job)
    assert gain["status"] == "unresolved_gain" and "readout" not in gain
job["project"]["components"][1] = builders.window(
    "P", material="G", position=(4., .0004, 0), thickness_mm=2.,
    clear_radius_mm=.001).model_dump(mode="json", by_alias=True)
crop = cam.solve(**job)
assert crop["status"] == "unresolved_crop" and "readout" not in crop
print("flight, excess, crop", late["flight_J"], -gain["residual_J"], crop["clipped_J"])

# Front quarter-wave transformer and bare rear. Separate direct and first
# round trip in time. Static limit via large plate inertia, no thermal moment.
case = cam.example()
case["project"]["components"][1] = builders.window(
    "P", material="G", position=(4., 0., 0.), thickness_mm=2.,
    clear_radius_mm=.1).model_dump(mode="json", by_alias=True)
pulse = np.zeros((1, 3, 5, 2, 2))
pulse[..., 0, 0] = 1e-7
case.update(layers=[[dict(n=2., thickness_nm=75.)], []], reflection=[0., 0.],
            drive_sqrt_J=pulse, piston_nm=[0.]*121, dt_s=1.5/cam.paths.C)
case["plate"].update(kg_m2=1e5, curvature_per_m_K=0.)
result = cam.solve(**case)
a = np.asarray([row["arrival_sqrt_J"] for row in result["history"]])@[1, 1j]
direct = 1e-7j*np.sqrt((1-(2.5/5.5)**2)*.96)
ghost = direct*.2*(-2.5/5.5)
np.testing.assert_allclose(a[6, :, :, 0], direct, atol=1e-16)
np.testing.assert_allclose(a[10, :, :, 0], ghost, atol=1e-16)
print("direct and ghost", a[6, 0, 0, 0], a[10, 0, 0, 0])
