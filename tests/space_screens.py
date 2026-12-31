"""Closed-form coherent splitter, multiple returns and pixel ownership."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import space_field as sf


def pairs(x):
    return np.stack((x.real, x.imag), axis=-1).tolist()


def value(x):
    return np.array(x)@[1,1j]


def close(x, y):
    np.testing.assert_allclose(x, y, atol=1e-14, rtol=1e-12)


modes = pairs(np.eye(2).reshape(2,1,1,2))
left = dict(center_nm=[0,0,0], axes=np.eye(3).tolist(), pitch_nm=500, modes=modes)
right = dict(left, center_nm=[0,0,20000], axes=np.diag([1,-1,-1]).tolist())
t = 1/np.sqrt(2)
r = 1j*t
g = -.025j
split = np.kron([[r,t],[t,r]],np.eye(2))
screen = dict(center_nm=[0,0,10000], axes=left["axes"], pitch_nm=500,
              shape=[1,1], scattering=pairs(split))
case = dict(wavelength_nm=1000, windows=[left,right], screens=[screen],
            drive=pairs(np.array([1,0,1j,0])), samples=True)
out = sf.solve(**case)
cli = [sys.executable, "-I", "-m", "os_photonics.space_field"]
assert json.loads(subprocess.check_output(cli,input=json.dumps(case),text=True)) == out
close(value(out["received"]), [2*r*g*g,0,0,0])
close(out["screens"][0]["outgoing_W"], [0,2*abs(g)**2])
close(out["uncaptured_W"], 2-2*abs(g)**4)
close(out["screen_deficit_W"], 0)
close(value(out["S"]), value(out["S"]).T)

# Second splitter separated by the same gap. Sum geometric round trips.
second = dict(screen, center_nm=[0,0,20000])
far = dict(right, center_nm=[0,0,30000])
cavity = sf.solve(**dict(case, screens=[screen,second], windows=[left,far],
                         drive=pairs(np.array([0,1,0,0]))))
den = 1-r*r*g*g
close(value(cavity["received"]), [0,g*g*(r+t*t*r*g*g/den),0,-g**3*t*t/den])
close(cavity["screen_residual_sqrt_W"], 0)
close(cavity["screen_deficit_W"], 0)
print("cavity", cavity["received"], cavity["uncaptured_W"])

# Swap polarization in the left pixel. The right pixel removes all input.
# Split into two smaller screens with the same centers for comparison.
swap = np.eye(4)[::-1]
pixel = dict(screen, center_nm=[-250,0,10000], scattering=pairs(swap))
stop = dict(screen, center_nm=[250,0,10000], scattering=pairs(0*swap))
both = dict(screen, shape=[2,1], scattering=pairs(np.array([[swap,0*swap]])))
one = dict(case, drive=pairs(np.array([1,0,0,0])))
joined = sf.solve(**dict(one, screens=[both]))
separate = sf.solve(**dict(one, screens=[pixel,stop]))
overlap = sf.solve(**dict(one, screens=[pixel,both]))
for candidate in [joined,separate,overlap]:
    assert candidate["screen_deficit_W"] > 0
    close(value(candidate["S"]), value(joined["S"]))
    close(candidate["screen_deficit_W"], joined["screen_deficit_W"])
    close(candidate["uncaptured_W"]+candidate["screen_deficit_W"]+
          sum(row["intercepted_W"] for row in candidate["windows"]), 1)
assert overlap["screens"][1]["shadowed_coplanar_pixels"] == 1
assert abs(value(joined["received"])[3]) > 1e-5
assert joined["absorbed_W"] is None
with np.testing.assert_raises(ValueError):
    # Each single input has unit output power but coherent drives can gain.
    sf.solve(**dict(case, screens=[dict(screen, scattering=pairs(abs(split)))]))
assert sf.solve(**dict(case, screens=[dict(screen, pitch_nm=30000)]))["status"] == "unresolved_interception"
