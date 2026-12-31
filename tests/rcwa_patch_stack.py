"""Synthetic finite stripes. Run against a noneditable installation."""
import json
import subprocess
import sys

import numpy as np
from numpy.testing import assert_allclose as close
from os_photonics import rcwa_patch, rcwa_patch_stack as stack


def unpack(x):
    a = np.array(x)
    return a[..., 0]+1j*a[..., 1]


case = dict(stack.example(), rays=[[0, 0, -1], [.6, 0, -.8]])
r = json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.rcwa_patch_stack"],
    input=json.dumps(case).encode()))
fine = r["fine"]
assert r["status"] == "within_tolerance"
assert r["changes"]["balance"] < 1e-7
drive = np.array([.6, .8j])
close(sum(fine["heat_W"]), 1e-12*np.vdot(drive, unpack(fine["absorption_nm2"]) @ drive).real,
      atol=1e-22)
for p in range(2):
    for layer, segment, volume in ((0, 0, 31*51*27), (0, 1, 44*51*27), (1, 0, 75*51*19)):
        close(sum(d["volume_nm3"] for d in r["parts"]
                  if (d["period"], d["layer"], d["segment"]) == (p, layer, segment)), volume)
for probe in fine["probes"]:
    a, b = probe["background"], probe["scattered"]
    def flux(x, y):
        return np.cross(unpack(x["E"]) @ drive, (unpack(y["Z0H"]) @ drive).conj()).real
    close(probe["interference_flux_ratio"], flux(a,b)+flux(b,a), atol=2e-15)
    assert np.linalg.norm(flux(a,b)+flux(b,a)) > 1e-4
print("heat W, balance, interference", sum(fine["heat_W"]), r["changes"]["balance"],
      fine["probes"][0]["interference_flux_ratio"])

# A pitch of vacuum as external gap or first support slab. Same physical probes.
gap = stack.solve(**dict(case, gap_nm=40, probes=[[1, 0, -4], [1, 0, 3]]))
slab = stack.solve(**dict(case, support=[dict(epsilon_r=1, cells=1), *case["support"]],
                          probes=[[1, 0, -3], [1, 0, 4]]))
for k in ("amplitude_nm", "heat_W", "scattering_nm2"):
    close(gap["fine"][k], slab["fine"][k], atol=1e-17, rtol=1e-10)
for a, b in zip(gap["fine"]["probes"], slab["fine"]["probes"]):
    close(a["xyz_nm"], b["xyz_nm"])
    close(a["total"]["E"], b["total"]["E"], atol=1e-12)

# Independent discrete normal-incidence admittance and centered E.
blank = stack.solve(**dict(case, layers=[dict(thickness_nm=32, segments=[[75, 1]])],
                           angle_deg=0, azimuth_deg=0, support=[dict(epsilon_r=2.25)]))
q, qb = 2*np.arcsin(np.pi*40/600*np.array([1, 1.5]))
ref = (np.sin(q)-np.sin(qb))/(np.sin(q)+np.sin(qb))
close(unpack(blank["reflection_ps"]), ref)
close(blank["fine"]["amplitude_nm"], 0)
for i, probe in enumerate(blank["fine"]["probes"]):
    z = probe["xyz_nm"][2]/40
    u = ((1+ref)*np.exp(1j*qb*(z-.8))*np.cos(qb/2) if i else
         (np.exp(1j*q*(z-.8))+ref*np.exp(-1j*q*(z-.8)))*np.cos(q/2))
    close(unpack(probe["total"]["E"]), np.eye(3,2)*np.exp(.8j*q)*u, atol=1e-14)

# Vacuum reduction to the separate homogeneous dense operator and sphere integral.
aligned = dict(source="synthetic", wavelength_nm=600, pitch_nm=40, period_nm=80, periods=2,
               length_y_nm=40, angle_deg=18, azimuth_deg=51, nodes=32, rays=case["rays"],
               layers=[dict(thickness_nm=40, segments=[[40, [1.6, .02]], [40, 1]])])
old = rcwa_patch.solve(**aligned)
new = stack.solve(**aligned, jones=case["jones"], irradiance_W_m2=1, support=[dict(epsilon_r=1)])
for k in ("scattering_nm2", "absorption_nm2", "amplitude_nm"):
    close(unpack(old["fine"][k]), unpack(new["fine"][k]), rtol=1e-8, atol=1e-10)
for bad in (dict(probes=[[0,0,-1]]), dict(support=[dict(epsilon_r=[2, -.1])]),
            dict(gap_nm=-1), dict(rays=[[0,0,1]])):
    with np.testing.assert_raises(ValueError):
        stack.solve(**dict(case, **bad))

# First Born derivative of a single lossy cube at a glass interface.
# At normal backscatter each x edge has the same source and receive factor.
eta = 1e-7
weak = stack.solve(**dict(case, period_nm=40, periods=1, length_y_nm=40, probes=[],
                          angle_deg=0, azimuth_deg=0, support=[dict(epsilon_r=2.25)],
                          layers=[dict(thickness_nm=40, segments=[[40, [1, eta/2]]])]))
field = np.array([1+ref*np.exp(2j*q), (1+ref)*np.exp(1j*q)])
t = 2*np.pi*40/600
born = 40*t*t/(4*np.pi*np.sqrt(np.cos(q/2)))*1j*eta*np.mean(field**2)
close(unpack(weak["fine"]["amplitude_nm"])[0,0,0], born, rtol=2e-7)
close(unpack(weak["fine"]["absorption_nm2"])[0,0], t*40**2*eta*np.mean(abs(field)**2), rtol=2e-7)
