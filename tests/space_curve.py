"""Synthetic off-axis native shadows, branch accounting and angular clocks."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_photonics import space_comb as comb, space_paths as sp


source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
limits = dict(max_hits=3, max_reflections=0, pixel_masks=True)
route = dict(source="A", observation="D", wavelength_nm=600, pitch_nm=400,
             vector=True, angular_delays=True)


def scene(*components, normal=(1, 0, 0)):
    sensor = b.observation_plane("D", position=(.06, 0, 0), normal=normal)
    return ProjectSnapshot(components=(source, *components), observations=(sensor,)
                           ).model_dump(mode="json", by_alias=True)


dump = b.beam_dump("X", position=(.02, .0008, 0), axis=(1, 0, 0), radius_mm=.0005)
splitter = b.npbs("B", position=(.03, 0, 0), normal=(-1, 0, 0))
field = np.zeros((1, 7, 2), complex)
field[..., 0] = 1/np.sqrt(7)
for shape, depth in (
    (dict(geometry="sphere", center_mm=[0, 0, .002], cap_axis=[0, 0, -1],
          radius_mm=.002, aperture_radius_mm=.0005), .002-np.sqrt(.002**2-.0004**2)),
    (dict(geometry="sag", origin_mm=[0, 0, 0], normal=[0, 0, 1], u_axis=[1, 0, 0],
          aperture=dict(shape="circle", radius_mm=.0005), curvature_per_mm=500.,
          conic=-1.), .0004**2*250)):
    project = scene(dump, splitter)
    project["components"][1]["surfaces"] = [dict(shape, surface_id="dump", interaction=dict(kind="absorber"))]
    job = dict(route, field_sqrt_W=sp._pairs(field), project=project)
    packet = sp.discover(**job, **limits)
    shadow = packet["arrivals"][0]["path"][0]
    assert shadow["masked_pixels"] == 3
    np.testing.assert_allclose(shadow["mask_depth_mm"], [.02, .02+depth], rtol=1e-10)
    budget = packet["branch_budget"]
    np.testing.assert_allclose([budget["clipped_W"], budget["limited_W"], budget["arrival_W"]],
                               [3/7, 2/7, 2/7], atol=1e-13)
    np.testing.assert_allclose(budget["residual_W"], 0., atol=1e-14)
    replay = sp.solve(**job, branch=packet["branches"][0])
    np.testing.assert_allclose(replay["field_sqrt_W"], packet["field_sqrt_W"], atol=1e-13)
    print(shape["geometry"], shadow["mask_depth_mm"], budget)
    # Another optical face cutting through the sampled shadow depth is unresolved.
    project["components"][2]["pose"]["position_mm"][0] = .02+depth/2
    with np.testing.assert_raises_regex(ValueError, "ambiguous"):
        sp.discover(**job, **limits)

# Fixed transverse period of 1 um. The on-axis and first orders both
# accumulate integer cycles, but the second envelope is 25% later.
x = np.arange(-2, 3)
mode = np.zeros((1, 1, 5, 2), complex)
mode[0, 0, :, 0] = (1+np.exp(2j*np.pi*x/5))/np.sqrt(10)
channel = dict(route, pitch_nm=200, launch=sp._pairs(mode), collect=sp._pairs(mode),
               routing=sp._pairs(np.array([[0.], [1.]])), project=scene(), discovery=limits)
bench = json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_comb", "--bench"],
    input=json.dumps(dict(channels=[channel])), text=True))
taps = bench["comb"][0]["taps"]
times = [.06/sp.C, .075/sp.C]
np.testing.assert_allclose([t["delay_s"] for t in taps], times, rtol=1e-12)
np.testing.assert_allclose([np.array(t["matrix"][1][0])@[1, 1j] for t in taps], .5, atol=1e-12)
history = [dict(time_s=4e-13, bench=dict(emitted=[[1, 0], [0, 0]]))]
g = comb.gates(bench=bench, history=history,
               windows=[dict(gate_s=[0., 4e-13], analyzers=[[[1, 0]]])])[0]
np.testing.assert_allclose(g["energy_J"], 4e-13-times[1]+.25*(times[1]-times[0]), rtol=1e-12)
print("pulse", times, g["energy_J"])

# Phase derivative from independent free propagation at fixed transverse
# spatial frequency, including tilt. Compare the coherent sum to direct field.
channel.update(project=scene(normal=(.96, .28, 0)), routing=[[[0, 0]], [[.25, 0]]])
bench = comb.bench(channels=[channel])
taps = bench["comb"][0]["taps"]
def phase(omega):
    return (.06-.28*.0002*x)[:, None]*np.sqrt((omega/sp.C)**2-(2*np.pi*np.array([0., 1000.]))**2)

omega = 2*np.pi*sp.C/.0006
step = 1e-5*omega
reference = (phase(omega+step)-phase(omega-step))/(2*step)
np.testing.assert_allclose([t["delay_s"] for t in taps], np.sort(reference.ravel()), rtol=1e-9)
r = sp.solve(**dict(route, pitch_nm=200), project=channel["project"], branch=[], field_sqrt_W=sp._pairs(mode[0]))
target = .25*np.vdot(mode, np.array(r["field_sqrt_W"])@[1, 1j])
actual = sum(np.array(t["matrix"][1][0])@[1, 1j] for t in taps)
np.testing.assert_allclose(actual, target, atol=1e-13)
print("tilt", len(taps), abs(actual-target))
