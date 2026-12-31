"""Finite-gate cross correlation, moving mirror clock and paraxial beam walk-off."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from scipy.integrate import quad

from os_photonics import space_envelope as envelope

check = np.testing.assert_allclose
unit = 1e-12
c = 299792458e9
job = envelope.example()
out = envelope.solve(**job)
check(out["residual_J"], 0., atol=1e-26)
assert out["clipped_J"] > 0 and out["heat_J"] > 0
for key in ("reflection", "transmission"):
    check(sum(out[key]["gate_J"]), out[key]["energy_J"])
cmd = [sys.executable, "-BI", "-m", "os_photonics.space_envelope"]
assert json.loads(subprocess.check_output(cmd+["--example"])) == job
assert json.loads(subprocess.check_output(cmd, input=json.dumps(job).encode())) == out

# Plane wave, one cell, quarter wave layer. Compute the finite-window
# interference separately from each single-pulse energy in launch time.
for pulse in job["pulses"]:
    pulse["xy_sqrt_W"] = [[[[1., 0.], [0., 0.]]]]
beta = 1e-5
z = 90000.
delay = .05*unit
face = job["face"]
face.update(z_nm=z, slope_xy=[0., 0.])
face["table"][0].update(nk=[[1.5, 0.]], delay_sp_s=[delay]*2)
job.update(velocity_m_s=beta*c*1e-9, fields=True)
R = (5/13)**2
a = (1+beta)/(1-beta)


def ray(t):
    hit = (z+c*t)/(c-job["velocity_m_s"]*1e9)
    z_out = z+job["velocity_m_s"]*1e9*(hit+delay)
    return hit+delay+z_out/c


lo, hi = .77, 1.31
job["gates_s"] = [[ray(lo*unit), ray(hi*unit)]]
out = envelope.solve(**job)
image = out["reflection"]
check(out["mechanical_J"]/out["incident_J"], 2*beta*R/(1+beta), rtol=1e-12)
check(image["energy_J"]/out["incident_J"], R/a)
check(out["transmission"]["energy_J"]/out["incident_J"], 1-R)


def triangle(t):
    return max(0., 1-abs(t-1))


def cross(delta, other):
    return quad(lambda t: triangle(t-delta)*triangle(t-other), lo, hi,
                points=[1.], epsabs=1e-14)[0]


gate = unit*R/a*(cross(0, 0)+.34*cross(.5, .5)-cross(0, .5))
check(image["gate_J"][0], gate, rtol=1e-12)
print("finite gate J, dimensionless overlap", image["gate_J"][0], cross(0, .5))

# Restore the carrier shift at a detector time inside the overlap.
ts = np.asarray(image["time_s"])
x, y = np.asarray(image["baseband_xy_sqrt_W"])[:, 0, 0, 0].T
t = ray(1.1*unit)
value = np.interp(t, ts, x+1j*y)*np.exp(1j*t*image["phase_rate_rad_s"])
phase = 2*np.pi*c*(t-1.1*unit-delay)/600
check(value, -5/13*(.9+.6*(-.5+.3j))*np.exp(1j*phase)/a, rtol=1e-11)
cancel = deepcopy(job)
cancel["pulses"][1] = dict(cancel["pulses"][0], envelope=[[0, 0], [-1, 0], [0, 0]])
null = envelope.solve(**cancel)
assert null["incident_J"] == null["reflection"]["energy_J"] == 0.

# A phase ramp makes a Gaussian's centroid move by 2*slope*z.
# Vary the tilt sign. A nearly flat temporal profile keeps differential
# delay negligible. Large periodic window suppresses wraparound.
x = np.arange(-64, 65)*1000.
u = np.exp(-(x/12000.)**2)
xy = np.zeros((1, len(x), 2, 2))
xy[0, :, 0, 0] = u
job.update(fields=False, pitch_nm=1000., velocity_m_s=0., sensor_z_nm=400000., gates_s=[])
job["pulses"] = [dict(time_s=[0., 1e-9, 2e-9], xy_sqrt_W=xy.tolist(),
                      envelope=[[0, 0], [1, 0], [0, 0]])]
for slope in (.02, -.02):
    face.update(radius_nm=1e6, z_nm=300000., slope_xy=[slope, 0.])
    out = envelope.solve(**job)
    intensity = np.asarray(out["reflection"]["cell_J"])[0]
    centroid = intensity@x/intensity.sum()
    print("walk-off nm", centroid, "ray prediction", 2*slope*face["z_nm"])
    check(centroid, 2*slope*face["z_nm"], atol=.01)
    check(out["residual_J"], 0., atol=1e-22)
    check(np.asarray(out["transmission"]["cell_J"])[0]@x/out["transmission"]["energy_J"],
          0., atol=.01)

for bad in ([1., 2., 2.], [1., 0., 2.]):
    job["pulses"][0]["time_s"] = bad
    with np.testing.assert_raises(ValueError):
        envelope.solve(**job)
