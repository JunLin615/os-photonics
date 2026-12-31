"""Synthetic curved screens, coherent delayed histories and native reverse passes."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_photonics import space_comb as comb, space_paths as sp


source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
mask = b.beam_dump("X", position=(.024, 0, 0), axis=(1, 0, 0), radius_mm=.00029)
x = np.arange(-2, 3)
pitch = .0002
pol = np.array([1., 1j])/np.sqrt(2)
input_field = np.ones((1, 5, 1))*pol/np.sqrt(5)
limits = dict(max_hits=1, max_reflections=0, pixel_masks=True)
route = dict(source="A", observation="D", wavelength_nm=600, pitch_nm=200,
             vector=True, angular_delays=True, max_delay_fields=4, mask_slices=4)


def scene(*others):
    project = ProjectSnapshot(components=(source, mask, *others), observations=(sensor,))
    return project.model_dump(mode="json", by_alias=True)


# Independent plane-wave synthesis using only the three propagating orders.
q = np.arange(-1, 2)
basis = np.exp(2j*np.pi*np.outer(x, q)/5)/np.sqrt(5)
cos = np.sqrt(1-(.6*q)**2)
def gap(z):
    return np.exp(2j*np.pi*z/.0006*cos)


for shape, dz in (
    (dict(geometry="sphere", center_mm=[0, 0, .0005], cap_axis=[0, 0, -1],
          radius_mm=.0005, aperture_radius_mm=.00029), .0005-np.sqrt(.0005**2-pitch**2)),
    (dict(geometry="sag", origin_mm=[0, 0, 0], normal=[0, 0, 1], u_axis=[1, 0, 0],
          aperture=dict(shape="circle", radius_mm=.00029), curvature_per_mm=2000.,
          conic=-1.), pitch**2*1000)):
    project = scene()
    face = dict(shape, surface_id="dump", interaction=dict(kind="absorber"))
    project["components"][1]["surfaces"] = [face]
    job = dict(route, project=project, field_sqrt_W=sp._pairs(input_field), **limits)
    discovered = sp.discover(**job)
    path = discovered["arrivals"][0]["path"]
    assert [r["masked_pixels"] for r in path[:-1]] == [1, 2]
    assert [r["mask_plane"] for r in path[:-1]] == [0, 1]
    np.testing.assert_allclose([r["length_mm"] for r in path], [.024, dz, .036-dz])
    # Two orthogonal cuts act in real space. The second can see diffracted light.
    first = gap(.024)[1]*basis[:, 1]*(x != 0)
    through = (basis.conj().T@first)*gap(dz)
    second = (basis@through)*(abs(x) != 1)
    final = basis@(gap(.036-dz)*(basis.conj().T@second))
    np.testing.assert_allclose(np.asarray(discovered["field_sqrt_W"])@[1, 1j],
                               (final[:, None]*pol)[None], atol=1e-12)
    budget = discovered["branch_budget"]
    np.testing.assert_allclose(budget["clipped_W"], .2+np.linalg.norm(through)**2-np.linalg.norm(second)**2)
    np.testing.assert_allclose(budget["residual_W"], 0., atol=1e-14)
    collapsed = sp.discover(**dict(job, mask_slices=1))
    assert abs(collapsed["coherent_W"]-discovered["coherent_W"]) > .01
    with np.testing.assert_raises_regex(ValueError, "max_delay_fields"):
        sp.discover(**dict(job, max_delay_fields=2))

    modes = sp._pairs(input_field[None])
    channel = dict(route, project=project, discovery=limits, launch=modes, collect=modes,
                   routing=sp._pairs(np.array([[.1], [.3]])))
    bench = json.loads(subprocess.check_output(
        [sys.executable, "-BI", "-m", "os_photonics.space_comb", "--bench"],
        input=json.dumps(dict(channels=[channel])), text=True))
    taps = bench["comb"][0]["taps"]
    signals = [(t["delay_s"], np.array(t["matrix"][1][0])@[1, 1j]) for t in taps]
    signals = [(t, z) for t, z in signals if abs(z) > 1e-13]
    expected = .3*gap(.036-dz)[1]*(basis[:, 1].conj()*(abs(x) != 1)@basis)*through
    t0, t1 = .06/sp.C, (.06+.25*dz)/sp.C
    np.testing.assert_allclose([t for t, z in signals], [t0, t1], rtol=1e-12)
    np.testing.assert_allclose([z for t, z in signals], [expected[1], expected[0]+expected[2]], atol=1e-12)
    history = [dict(time_s=4e-13, bench=dict(emitted=[[1, 0], [0, 0]]))]
    windows = [dict(gate_s=[0., 4e-13], analyzers=[[[1, 0]]])]
    energy = comb.gates(bench=bench, history=history, windows=windows)[0]["energy_J"]
    np.testing.assert_allclose(energy, (t1-t0)*abs(expected[1])**2+(4e-13-t1)*abs(expected.sum())**2,
                               rtol=1e-12)
    print(shape["geometry"], budget, signals, energy)

    # Two native splitters place the absorber inside a finite return path.
    cavity = scene(*[b.npbs(k, position=(z, 0, 0), normal=(-1, 0, 0))
                     for k, z in zip("BC", [.012, .042])])
    cavity["components"][1]["surfaces"] = [face]
    result = sp.discover(**dict(job, project=cavity, max_reflections=2, max_hits=7,
                                max_delay_fields=None))
    assert [len(p) for p in result["branches"]] == [3, 7]
    masks = [r["masked_pixels"] for r in result["arrivals"][1]["path"] if "mask_plane" in r]
    assert masks == [1, 2, 2, 1, 1, 2]
    np.testing.assert_allclose(result["branch_budget"]["residual_W"], 0., atol=1e-14)
    print("returns", result["branch_budget"])
    replay = sp.solve(**dict(route, max_delay_fields=1024), project=cavity,
                      branch=result["branches"][1], field_sqrt_W=sp._pairs(input_field))
    angular = replay["angular"]
    histories = angular["histories"]
    assert len(histories) > 4
    np.testing.assert_allclose(sum(np.array(h["amplitude_sqrt_W"]) for h in histories),
                               angular["amplitude_sqrt_W"], atol=1e-12)
    np.testing.assert_allclose(min(h["prior_s"] for h in histories), .102/sp.C)
    print("reverse histories", len(histories))

# Off-axis tilted absorber. Its last sample can precede the chief-plane crossing.
tilted = b.beam_dump("X", position=(.024, .0003, 0), axis=(1, .5, 0), radius_mm=.00018)
project = ProjectSnapshot(components=(source, tilted), observations=(sensor,))
r = sp.discover(**route, **limits, project=project.model_dump(mode="json", by_alias=True),
                field_sqrt_W=sp._pairs(input_field))
assert len(r["branches"]) == 1
np.testing.assert_allclose([a["length_mm"] for a in r["arrivals"][0]["path"]],
                           [.02395, .0001, .03595])
