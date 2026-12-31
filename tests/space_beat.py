"""Independent two-plane-wave gate quadrature, thermal ODE, joint gain and coverage."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from os_photonics import space_beat as s
from os_photonics.space_paths import C

check = np.testing.assert_allclose
job = s.example()
original = deepcopy(job)
r = s.solve(**job)
assert job == original and r["status"] == "solved"
cmd = [sys.executable, "-BI", "-m", "os_photonics.space_beat"]
assert json.loads(subprocess.check_output(cmd, input=json.dumps(job), text=True)) == r
assert r["readout"]["above_threshold"] == [[False, True, None, False, False]]*3
check(r["source_J"], 2e-12)
check(r["isolated_J"]+r["interference_J"], r["detector_J"])
for row in r["thermal_steps"]:
    assert abs(row["residual_J"]) < 1e-26
    # An inactive pixel still heats via conduction.
    assert row["heat_J"][1][0] == 0 and row["temperature_K"][1][0] > 300
check(np.sum([row["pixel_J"] for row in r["thermal_steps"]], axis=0), r["readout"]["pixel_J"])
print(r["detector_J"], r["interference_J"], np.sum(r["readout"]["photo_C"]),
      np.max(r["thermal_steps"][-1]["temperature_K"]))

# Stationary image. Derive the wave at each column directly in world coordinates.
job["trajectory"]["offset_mm"][-1] = [0.]*3
job["trajectory"]["angles_rad"][-1] = 0.
job["subdivisions"] = 1
job["thermal"]["times_s"] = [0., 1.5e-6]
fixed = s.solve(**job)
wave = [a["wavelength_nm"] for a in job["arms"]]
hz = C*1.e6*(wave[0]-wave[1])/(wave[0]*wave[1])
print("beat Hz", hz)
for col in [1, 2, 3]:
    y = (col-2)*.0004
    lengths = .06+y*np.sin([-.14, .14])
    on = lengths/C+[0., 1.e-7]
    off = on+1.e-6
    phase = 2*np.pi*lengths*1e6/wave+[0., .3]

    def power(t):
        u = np.exp(1j*(phase-2*np.pi*t*np.array([0., hz])))
        return np.cos(.14)*1.e-6/15*abs(u[(on <= t) & (t < off)].sum())**2

    def integrate(f):
        return quad(f, 0., 1.5e-6, epsabs=1e-26,
                    points=[*on, *off, .2e-6, 1.2e-6])[0]

    def response(t):
        return np.exp(-max(.2e-6-t, 0.)/8e-8)-np.exp(-max(1.2e-6-t, 0.)/8e-8)

    check(fixed["readout"]["pixel_J"][1][col], integrate(power), rtol=1e-10)
    check(fixed["readout"]["photo_C"][1][col],
          .5*.7*integrate(lambda t: power(t)*response(t)), rtol=1e-10)

# With a single oblique arm, the three identical rows reduce to a five-node
# continuous ODE. Integrate in microseconds, using only the illuminated period.
job["arms"].pop()
def derivative(t, rise):
    net = -8*rise+2*np.diff(np.pad(rise, 1, mode="edge"), 2)
    net[1:4] += np.cos(.14)*1e3/15*(.7+.003*rise[1:4])
    return net*.1

hot = solve_ivp(derivative, [0., 1.], np.zeros(5), rtol=1e-11, atol=1e-12)
def cool(t, rise):
    return -.8*rise+.2*np.diff(np.pad(rise, 1, mode="edge"), 2)

cold = solve_ivp(cool, [1., 1.5-.06e6/C], hot.y[:, -1], rtol=1e-11, atol=1e-12)
errors = []
for n in (12, 48, 192):
    job["thermal"]["times_s"] = np.linspace(0, 1.5e-6, n+1).tolist()
    result = s.solve(**job)
    last = result["thermal_steps"][-1]["temperature_K"][1]
    errors.append(max(abs(last-(300+cold.y[:, -1]))))
assert errors[2] < errors[1]/3 < errors[0]/9 and errors[2] < .01
print("thermal error K", errors)

# Identical packets at distinct input ports violate the joint budget. An
# independent coherence group suppresses the cross term. A phase flip cancels.
job["arms"].append(deepcopy(job["arms"][0]))
gain = s.solve(**job)
assert gain["status"] == "unresolved_gain" and "readout" not in gain
assert all(a["status"] == "solved" for a in gain["arms"])
print("joint deficit J", gain["detector_deficit_J"])
arm = job["arms"][-1]
arm["group"] = "independent"
check(s.solve(**job)["interference_J"], 0., atol=1e-26)
arm["group"] = "pair"
pulse = arm["pulses"][0]
pulse["field_sqrt_J"] = (-np.asarray(pulse["field_sqrt_J"])).tolist()
check(s.solve(**job)["detector_J"], 0., atol=1e-26)
arm["pulses"][0]["time_s"] = .9e-6
miss = s.solve(**job)
assert miss["status"] == "not_caught_by_end" and "readout" not in miss
check(miss["uncovered_source_J"], 1e-12)

# Censored and conflicting calibration samples do not manufacture a decision.
job = deepcopy(original)
cal = job["calibration"]
cal["samples"][1]["charge_C"][0][1] = 3e-14
out = s.solve(**job)["readout"]
assert out["above_threshold"][0][1] is None and out["threshold"]["inconsistent"][0][1]
cal["samples"].pop()
out = s.solve(**job)["readout"]
assert out["above_threshold"][0][1] is None and out["threshold"]["upper_closed_C"][0][1] is None
