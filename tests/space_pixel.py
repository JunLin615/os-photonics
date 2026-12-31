"""Area and fringe integrals, thermal motion, noisy counts and withheld decisions."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from scipy.special import ndtri
from scipy.stats import beta

from os_photonics import space_pixel as s
from os_photonics.space_paths import C

check = np.testing.assert_allclose

# A centered disk entirely inside the seven-by-five array, including cells
# outside the nominal center mask. Compare with its analytic area in pitch units.
for order in (2, 4, 8):
    _, w, owners = s._quadrature((5, 7), 1., [1., 1.], 2.18, order)
    area = w.sum()
    print("area error", order, area-np.pi*2.18**2)
check(area, np.pi*2.18**2, rtol=1e-10)
assert w[owners == 5].sum() > 0

# Known Gaussian scatter, common dose: exact binomial interval transformed
# into threshold charge. One-sided cases must retain infinite endpoints.
samples = [dict(temperature_K=[300.]*3, charge_C=[24e-15]*3, sigma_C=[3e-15]*3,
                tripped=[True, i < 4, False]) for i in range(10)]
cal = s.calibrate(samples=samples, slope_C_K=[2e-16]*3, confidence=.95, read_K=[305.]*3)
p = beta.ppf(.975, 5, 6), beta.ppf(.025, 4, 7)
check([cal[k][1] for k in ("lower_closed_C", "upper_closed_C")],
      (25.-3.*ndtri(p))*1e-15, rtol=1e-12)
assert cal["lower_closed_C"][0] is cal["upper_closed_C"][2] is None

job = s.example()
original = deepcopy(job)
r = s.solve(**job)
assert r["status"] == "solved" and job == original
assert r["feedback"][-1]["max_change_nm"] <= job["pixel"]["tolerance_nm"]
assert abs(r["feedback"][0]["detector_J"]-r["detector_J"]) > 1e-15
print(r["feedback"], r["interference_J"], np.sum(r["readout"]["photo_C"]),
      np.max(r["piston_nm"]), r["readout"]["above_threshold"])
for step in r["thermal_steps"]:
    assert abs(step["residual_J"]) < 1e-26
check(np.sum([a["pixel_J"] for a in r["thermal_steps"]], axis=0), r["readout"]["pixel_J"])
# Retarded position of a central node, including heated axial motion.
idx = r["node_pixel"].index(7)
x = r["node_xy_mm"][idx][0]
packet = r["arms"][0]["slices"][1]
t = packet["arrival_s"][idx][0][1]
theta = .08*t/1.5e-6
sag = np.interp(t, job["thermal"]["times_s"], np.array(r["piston_nm"])[:, 1, 2])*1e-6
distance = (.06-x*np.sin(theta)+sag*np.cos(theta))*np.cos(.14) - (
    x*np.cos(theta)+sag*np.sin(theta)+.00005*t/1.5e-6)*np.sin(.14)
# Source lies 60 um along its own ray from the nominal sensor center.
distance += .06*(1-np.cos(.14))
check(t-7.5e-7, distance/C, atol=1e-21, rtol=0)
field = np.asarray(packet["field_sqrt_J"][idx][0])
u = field[:, 0]+1j*field[:, 1]
check(u[1]/abs(u[1]), np.exp(2j*np.pi*distance*1e6/600), atol=1e-10, rtol=0)

job["pixel"].update(max_iterations=1, order=1)
bad = s.solve(**job)
assert bad["status"] == "unresolved_feedback" and "readout" not in bad
job["pixel"].update(piston_nm_K=np.zeros((3, 5)).tolist())
job["subdivisions"] = 1
job["trajectory"].update(angles_rad=[0., 0.], offset_mm=[[0.]*3]*2)
job["arms"][1] = deepcopy(job["arms"][0])
# Increase the active area to expose the duplicated port.
for a in job["arms"]:
    a["project"]["observations"][0]["aperture"]["radius_mm"] = .0007
job["pixel"].update(width_nm=[400., 400.], order=3)
gain = s.solve(**job)
print("duplicate deficit", gain["detector_deficit_J"])
assert gain["status"] == "unresolved_gain" and "readout" not in gain
job["arms"][1]["pulses"][0]["time_s"] = .9e-6
miss = s.solve(**job)
assert miss["status"] == "not_caught_by_end" and "readout" not in miss
check(miss["uncovered_source_J"], 1e-12)

# Two equal-frequency plane waves. Analytic sinc contrast on the central
# rectangle. Their overlap loss from differential delays is below 2e-10.
job["arms"] = original["arms"]
second = job["arms"][1]
second["wavelength_nm"] = second["project"]["components"][0]["source"]["wavelength_nm"] = 600.
second["pulses"][0]["time_s"] = 0.
job["pixel"].update(width_nm=[360., 340.], order=5)
cmd = [sys.executable, "-BI", "-m", "os_photonics.space_pixel"]
fixed = json.loads(subprocess.check_output(cmd, input=json.dumps(job), text=True))
contrast = np.sinc(2*np.sin(.14)*360/600)*np.cos(.3)
expected = 2e-12/15*np.cos(.14)*360*340/400**2*(1+contrast)
check(fixed["readout"]["pixel_J"][1][2], expected, rtol=3e-10)
print("central J", fixed["readout"]["pixel_J"][1][2], expected)
