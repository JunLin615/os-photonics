"""Independent vector, footprint, shadow and closed-loop checks on installed APIs."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import space_field as sf


def pairs(x):
    return np.stack((x.real, x.imag), axis=-1).tolist()


def matrix(x):
    return np.array(x) @ [1, 1j]


def close(x, y):
    np.testing.assert_allclose(x, y, atol=1e-13, rtol=1e-12)


case = sf.example()
row = sf.solve(**case)
cli = [sys.executable, "-I", "-m", "os_photonics.space_field"]
assert row == json.loads(subprocess.check_output(cli, input=subprocess.check_output(cli+["--example"])))
t = -.025j*np.sqrt(.8)
close(matrix(row["received"]), [t*t*.5/(1-.25*t*t), t/(1-.25*t*t), 0])
assert row["windows"][2]["intercepted_W"] == 0
unsafe = [dict(w, pitch_nm=5000) for w in case["windows"]]
assert sf.solve(**dict(case, windows=unsafe))["status"] == "unresolved_interception"

# Two emitters, 3:4:5 obliquity on both ends, local Y at the rolled receiver.
source = case["windows"][0]
left = dict(source, center_nm=[-3000,0,0])
right = dict(source, center_nm=[3000,0,0])
target = dict(source, center_nm=[0,0,4000], axes=[[0,1,0],[1,0,0],[0,0,-1]],
              modes=pairs(np.eye(2).reshape(2,1,1,2)))
multi = dict(windows=[left,right,target], wavelength_nm=1000, samples=True)
for sign in (1, -1):
    result = sf.solve(**multi, drive=pairs(np.array([1,sign,0,0])))
    close(matrix(result["received"]), [0,0,0,-.04j*(1+sign)])
    close(matrix(result["S"]), matrix(result["S"]).T)
    close(result["uncaptured_W"], 2-(.04*(1+sign))**2)

# A duplicate must neither receive nor emit into the shared field.
duplicate = sf.solve(**dict(multi, windows=[left,right,target,target]),
                     drive=pairs(np.ones(6)))
close(matrix(duplicate["S"])[4:], 0)
assert duplicate["windows"][3]["shadowed_coplanar_pixels"] == 1

# Uniform line of width 2 lambda, y polarized, far field at sin(theta)=1/4.
# Compare the continuous sinc transform at 10^5 wavelengths with quadrature.
errors = []
for n in (8, 32, 128):
    width = 2000
    pitch = width/n
    c = np.sqrt(15)/4
    a = dict(source, pitch_nm=pitch, modes=pairs(np.tile([0, 1], (1,1,n,1))/np.sqrt(n)))
    b = dict(target, center_nm=[25e6,0,c*1e8])
    report = sf.solve(windows=[a,b], wavelength_nm=1000, drive=pairs(np.array([1,0,0])), tile=7)
    value = matrix(report["received"])[1]
    scale = np.sqrt(width*pitch)*500*c/(1j*1e11)
    errors.append(abs(value/scale-np.sinc(.5)))
assert errors[2] < errors[1] < errors[0] and errors[2] < 2e-5
print("sinc errors", errors)

# Half a two-pixel receiver coincides with the preceding aperture.
half = dict(source, center_nm=[-250,0,10000], axes=np.diag([1,-1,-1]).tolist())
wide = dict(half, center_nm=[0,0,10000], modes=pairs(np.tile([1,0],(1,1,2,1))/np.sqrt(2)))
args = dict(wavelength_nm=1000, samples=True)
split = sf.solve(**args, windows=[source,half,wide], drive=[[1,0],[0,0],[0,0]])
solo = sf.solve(**args, windows=[source,wide], drive=[[1,0],[0,0]])
close(split["uncaptured_W"], solo["uncaptured_W"])
assert split["absorbed_W"] is None and split["windows"][2]["unresolved_mode_W"] > 0
assert split["windows"][2]["shadowed_coplanar_pixels"] == 1
