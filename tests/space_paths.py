"""Native tilted, dispersive and returning paths against independent formulas."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_optics.contracts.materials import ConstantIndexMaterial, PowerSeriesMaterial
from os_photonics import space_paths as sp


def run(**case):
    return json.loads(subprocess.check_output(
        [sys.executable, "-BI", "-m", "os_photonics.space_paths"], input=json.dumps(case), text=True))


source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
glass = ConstantIndexMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                              refractive_index=1.5, absorption_coefficient_per_mm=0.)
plate = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012, clear_radius_mm=.1)
rear = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
front = b.observation_plane("F", position=(.012, 0, 0), normal=(-1, 0, 0))
job = dict(source="A", wavelength_nm=600, observation="D", pitch_nm=200,
           field_sqrt_W=sp._pairs(np.ones((1, 1, 2), complex)))


def scene(components=(plate,), material=glass, detector=rear):
    return ProjectSnapshot(components=(source, *components), materials=(material,),
                           observations=(detector, front)).model_dump(mode="json", by_alias=True)


paths = sp.ghosts([["P", "front"], ["P", "back"]], 5)
assert len(paths["truncated"]) == 1
direct = paths["rear"][0]


def field(out):
    return np.array(out["field_sqrt_W"])@[1, 1j]


a = run(**job, branch=direct, project=scene())
np.testing.assert_allclose(field(a), .96, atol=1e-12)
for side, obs in (("rear", "D"), ("front", "F")):
    packet = [sp.solve(**dict(job, observation=obs), branch=path, project=scene())
              for path in paths[side]]
    total = sum(field(row) for row in packet)
    # At resonance the reflected field cancels. Compare finite geometric tail.
    np.testing.assert_allclose(abs(total), 1-.04**3 if side == "rear" else .2*.04**3, atol=1e-12)
    np.testing.assert_allclose(np.diff(sorted(row["delay_s"] for row in packet)), .036/sp.C)
    print(side, abs(total).ravel(), packet[0]["delay_s"])

# Analytic n = 1.2 um / lambda. Propagation phase is quadratic in omega.
law = PowerSeriesMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                          coefficients=(1.44,), exponents=(-2,), absorption_coefficient_per_mm=0.)
r = sp.solve(**job, branch=direct, project=scene(material=law))
np.testing.assert_allclose(r["delay_s"], (.048+4*.012)/sp.C)
np.testing.assert_allclose(r["material_gdd_s2"], .012*.0006*2/(np.pi*sp.C**2))
print("material", r["delay_s"], r["material_gdd_s2"])

# Independent Snell shift, optical path and Fresnel power at a tilted plate.
axis = (.8, .6, 0)
tilted = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012,
                  clear_radius_mm=.1, axis=axis)
ct = np.sqrt(1-.4**2)
step = .012/ct
shift = step*(.6*ct-.8*.4)
sensor = b.observation_plane("D", position=(.06, shift, 0), normal=(1, 0, 0))
r = sp.solve(**job, branch=direct, project=scene([tilted], detector=sensor))
np.testing.assert_allclose(r["path"][-1]["hit_mm"], [.06, shift, 0], atol=1e-15)
np.testing.assert_allclose(r["optical_length_mm"], .06+step*(1.5-.8*ct-.6*.4))
np.testing.assert_allclose(abs(field(r)[0, 0]), [4*.8*1.5*ct/u**2 for u in (1.5*.8+ct, .8+1.5*ct)])
print("tilted", shift, abs(field(r)[0, 0]))

# Phase ramp on tilted observation.
sensor = b.observation_plane("D", position=(.06, 0, 0), normal=axis)
u = np.ones((7, 7, 2), complex)
r = sp.solve(**dict(job, field_sqrt_W=sp._pairs(u)), branch=[], project=scene([], detector=sensor))
np.testing.assert_allclose(np.linalg.norm(field(r)[3, 3]), np.sqrt(1.6))
for i in (0, 1):
    expected = np.exp(2j*np.pi/3*r["detector_axes"][0][i])
    np.testing.assert_allclose(field(r)[3+i, 4-i], field(r)[3, 3]*expected, atol=1e-12)

# Decentered singlet. Compare the chief at the back focal plane with
# paraxial ABCD in (height, n*angle), independent of the tangent-plane map.
h = .002
lens = b.singlet_lens("L", material="G", position=(.1, h, 0), r1_mm=.5, r2_mm=-.5,
                      thickness_mm=.05, clear_radius_mm=.08)
back = b.observation_plane("D", position=(.65, 0, 0), normal=(1, 0, 0))
r = sp.solve(**dict(job, field_sqrt_W=sp._pairs(np.ones((33, 33, 2))), pitch_nm=500),
             branch=[["L", "front", "T"], ["L", "back", "T"]], project=scene([lens], detector=back))
height = h*.05/1.5
slope = h+(h-height)
expected = height+(.65-.125)*slope
np.testing.assert_allclose(r["path"][-1]["hit_mm"][1], expected, rtol=1e-4)
assert r["retained_W"] > 0
print("decenter", r["path"][-1]["hit_mm"][1], expected)
splitter = b.npbs("B", position=(.03, 0, 0), normal=(-1, 0, 0))
split = scene([splitter])
power = 0.
for choice, obs in (("T", "D"), ("R", "F")):
    r = sp.solve(**dict(job, observation=obs), branch=[["B", splitter.surfaces[0].surface_id, choice]], project=split)
    power += r["retained_W"]
np.testing.assert_allclose(power, 2.)
