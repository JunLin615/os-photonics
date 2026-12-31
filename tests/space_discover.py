"""Synthetic native instruments. No prescribed path or external observations."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_optics.contracts.materials import ConstantIndexMaterial
from os_photonics import space_comb, space_paths as sp


source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
glass = ConstantIndexMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                              refractive_index=1.5, absorption_coefficient_per_mm=0.)
plate = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012, clear_radius_mm=.1)
rear = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
limits = dict(max_hits=8, max_reflections=5)
route = dict(source="A", observation="D", wavelength_nm=600, pitch_nm=200,
             vector=True, pixel_delays=True)
field = sp._pairs(np.array([[[1., 0.]]]))


def scene(*components, detector=rear):
    model = ProjectSnapshot(components=(*components, source), materials=(glass,),
                            observations=(detector,))
    return model.model_dump(mode="json", by_alias=True)


job = dict(route, **limits, field_sqrt_W=field, project=scene(plate))
r = json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_paths", "--discover"],
    input=json.dumps(job), text=True))
assert [len(path) for path in r["branches"]] == [2, 4, 6]
np.testing.assert_allclose(r["coherent_W"], (1-.04**3)**2)
np.testing.assert_allclose(sum(t["prefix_W"] for t in r["terminals"])+r["sum_arrival_W"], 1)
assert len([t for t in r["terminals"] if t["reason"] == "escaped"]) == 4
print("plate", r["coherent_W"], r["sum_arrival_W"])
short = sp.discover(**dict(job, max_hits=1))
assert not short["branches"] and short["terminals"][0]["reason"] == "hit_limit"
dump = b.beam_dump("X", position=(.012, 0, 0), axis=(-1, 0, 0))
stop = b.aperture_stop("S", position=(.018, .002, 0), radius_mm=.001, axis=(1, 0, 0))
for optic, reason in ((dump, "absorber"), (stop, "blocked")):
    test = sp.discover(**dict(job, project=scene(plate, optic)))
    assert not test["branches"] and test["terminals"][0]["reason"] == reason

# Folded reflected path, transmitted light goes into a dump, component order reversed.
sensor = b.observation_plane("D", position=(.02, .04, 0), normal=(0, 1, 0))
dump = b.beam_dump("X", position=(.04, 0, 0), axis=(-1, 0, 0))
split = b.npbs("B", position=(.02, 0, 0), normal=(-1, 1, 0))
r = sp.discover(**dict(job, project=scene(dump, split, detector=sensor)))
assert r["branches"][0][0][2] == "R" and r["terminals"][0]["reason"] == "absorber"
np.testing.assert_allclose([r["coherent_W"], r["terminals"][0]["prefix_W"]], .5)
print("fold", r["coherent_W"], r["terminals"][0]["prefix_W"])

# One periodic Fourier order propagates along (.8,.6,0), detector tilted
# towards +y with normal (.96,.28,0). Its local x is (-.28,.96,0).
sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(.96, .28, 0))
project = scene(detector=sensor)
x = np.arange(-2, 3)
v = np.exp(2j*np.pi*x/5)[:, None]*np.array([1, 1j])/np.sqrt(10)
r = sp.discover(**dict(job, field_sqrt_W=sp._pairs(v[None]), project=project))
target = np.exp(2j*np.pi*(80+.352*x/3))[:, None]*np.array([1, 1j])*np.sqrt(.936/.8/10)
np.testing.assert_allclose((np.asarray(r["field_sqrt_W"])@[1,1j])[0], target, atol=1e-12)
times = (.06-.28*.0002*x)/sp.C
np.testing.assert_allclose(r["arrivals"][0]["pixel_delay_s"][0], times, rtol=1e-13)
print("tilt", r["coherent_W"], np.ptp(times))
modes = sp._pairs(v[None,None])
channel = dict(route, launch=modes, collect=modes, project=project, discovery=limits,
               routing=sp._pairs(np.array([[0.], [.6]])))
bench = space_comb.bench(channels=[channel])
taps = bench["comb"][0]["taps"]
np.testing.assert_allclose([t["delay_s"] for t in taps], times[::-1])
for tap, z in zip(taps, (.6*(v.conj()*target).sum(axis=1))[::-1]):
    np.testing.assert_allclose(np.array(tap["matrix"][1][0])@[1,1j], z, atol=1e-12)

# Independent Fourier sum after a single pixel is shaded. A small dump
# intercepts one side even though the nominal ray misses its disk.
pitch = .0004
nodes = x*pitch
light = np.zeros((1, 5, 2), complex)
light[..., 0] = 1/np.sqrt(5)
masks = dict(limits, pixel_masks=True)
narrow = dict(route, pitch_nm=400)
for y in (0., pitch):
    shade = b.beam_dump("X", position=(.02, y, 0), axis=(1, 0, 0), radius_mm=.00015)
    project = scene(shade)
    result = sp.discover(**narrow, **masks, field_sqrt_W=sp._pairs(light), project=project)
    assert result["branches"] == [[["X", "dump", "M"]]]
    row = result["arrivals"][0]["path"][0]
    assert row["masked_pixels"] == 1
    np.testing.assert_allclose([row["clipped_W"], result["coherent_W"]], [.2, .8])
    reference = np.zeros(5, complex)
    for order in x:
        freq = order/(5*pitch)
        z = np.sqrt((1/.0006)**2-freq**2)
        reference += (np.exp(2j*np.pi*(.02/.0006+.04*z+nodes*freq))
                      * np.sum(np.exp(-2j*np.pi*freq*nodes[nodes != y]))/5/np.sqrt(5))
    out = np.array(result["field_sqrt_W"])@[1, 1j]
    np.testing.assert_allclose(out[0, :, 0], reference, atol=1e-12)
    modes = sp._pairs(light[None])
    channel = dict(narrow, project=project, discovery=masks, launch=modes, collect=modes,
                   routing=sp._pairs(np.array([[0.], [1.]])))
    tap = space_comb.bench(channels=[channel])["comb"][0]["taps"][0]
    np.testing.assert_allclose(np.array(tap["matrix"][1][0])@[1,1j],
                               reference.sum()/np.sqrt(5), atol=1e-12)
    print("shadow", y, row["clipped_W"], result["coherent_W"], max(abs(out[0, :, 0]-reference)))

stop = b.aperture_stop("S", position=(.02, 0, 0), axis=(1, 0, 0), radius_mm=.00015)
packet = sp.discover(**narrow, **masks, field_sqrt_W=sp._pairs(light), project=scene(stop))
np.testing.assert_allclose(packet["coherent_W"], .2)
packet = sp.discover(**narrow, **masks, field_sqrt_W=sp._pairs(light), project=scene(dump))
assert not packet["branches"] and packet["terminals"][0]["reason"] == "opaque_mask"
np.testing.assert_allclose(packet["terminals"][0]["masks"][0]["clipped_W"], 1.)
