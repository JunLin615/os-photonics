"""Synthetic native PBS with two incident planes and finite conjugate imaging."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_photonics import space_field as sf


def run(case):
    return json.loads(subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.space_field"],
                                             input=json.dumps(case), text=True))


pbs = b.pbs("B", position=(0,0,0), normal=(0,0,1))
lens = b.thin_lens("L", focal_length_mm=.1, clear_radius_mm=.012, position=(0,0,.2), axis=(0,0,1))
project = ProjectSnapshot(components=(pbs,lens)).model_dump(mode="json", by_alias=True)
anchor = ["component","B"]
window = dict(anchor=anchor, pitch_nm=500, shape=[1,1])
patch = dict(window, scattering="directional")
beam = [[[[1,0],[0,0]]]]
case = dict(project=project, wavelength_nm=1000, drive=[], iteration={}, samples=True,
            windows=[dict(window, offset_mm=[-.006,0,-.008]),
                     dict(window, offset_mm=[0,-.006,-.008])],
            screens=[patch], illumination=[beam,beam])
report = run(case)
assert report["status"] == "solved"
out = np.array(report["screens"][0]["outgoing_sqrt_W"])@[1,1j]
# Both rays deliver the same x at the face, only the first is p.
np.testing.assert_allclose(out[:,0,0], [[-.02j,0],[.02,0]], atol=2e-15)
print("native two-direction", report["screens"][0]["outgoing_W"])
opposite = [[[[ -1,0],[0,0]]]]
assert sf.solve(**dict(case, illumination=[beam,opposite]))["status"] == "unresolved_angular_gain"
# Switch to the other side with an intermediate return. A constant NPBS
# must reproduce a fixed local operator on every path in both directions.
project["components"][0] = b.npbs("B", position=(0,0,0), normal=(0,0,1)).model_dump(mode="json",by_alias=True)
extra = dict(window, offset_mm=[0,0,.02], scattering=sf._pairs(np.eye(4)*.8))
multi = dict(case, screens=[extra,patch])
fixed = dict(case, screens=[extra,dict(patch,scattering="npbs")])
a, c = sf.solve(**multi), sf.solve(**fixed)
assert a["status"] == c["status"] == "solved"
for x,y in zip(a["screens"], c["screens"]):
    np.testing.assert_allclose(x["outgoing_sqrt_W"],y["outgoing_sqrt_W"],atol=2e-15)
assert sum(a["screens"][1]["incident_W"]) > a["screens"][1]["incident_W"][1] > 0

# Two f to two f. At the conjugate the near-paraxial integral has nearly
# constant phase across the disk, scale checked against continuous Fresnel.
screen = dict(anchor=["component","L"], pitch_nm=1000, shape=[24,24],
              scattering="thin_lens", piston_rad=.3)
source = dict(window, anchor=screen["anchor"], offset_mm=[0,0,-.2])
sensor = dict(source, offset_mm=[0,0,.2], local_axes=np.diag([1,-1,-1]).tolist())
image = dict(case, windows=[source,sensor], screens=[screen], illumination=[beam,None])
reference = -(500/(1000*200000))**2*np.pi*12000**2*np.exp(.3j)
def amplitude(job):
    result = sf.solve(**job)
    assert result["status"] == "solved"
    return complex(*result["windows"][1]["field_sqrt_W"][0][0][0])
focused = amplitude(image)
np.testing.assert_allclose(focused, reference, rtol=.02)
finer = dict(image, screens=[dict(screen, shape=[48,48], pitch_nm=500)])
np.testing.assert_allclose(amplitude(finer), reference, rtol=.01)
unfocused = dict(image, screens=sf.register(project=project, wavelength_nm=1000,
                 windows=[], screens=[screen])["screens"])
s = np.array(unfocused["screens"][0]["scattering"])@[1,1j]
unfocused["screens"] = [dict(screen, scattering=sf._pairs(abs(s)))]
unfocused["screens"][0].pop("piston_rad")
assert abs(amplitude(unfocused)) < .4*abs(focused)
print("conjugate", focused, reference)
with np.testing.assert_raises(ValueError):
    sf.solve(**dict(image,screens=[dict(screen,shape=[16,16])]))

# Interpolate inverse focal length and transmitted power independently.
model = project["components"][1]["surfaces"][0]
model["interaction"] = dict(kind="tabulated_thin_lens", wavelength_nm=[900,1100],
    focal_length_mm=[.08, 1/7.5], transmittance=[.5,1.],
    focal_interpolation="linear_in_optical_power", transmittance_interpolation="linear")
np.testing.assert_allclose(amplitude(image), focused*np.sqrt(.75), atol=1e-14)
with np.testing.assert_raises(ValueError):
    sf.solve(**dict(image,wavelength_nm=1200))
