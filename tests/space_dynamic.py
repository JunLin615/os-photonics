"""Thermal feedback and dispersion against independent retarded path sums."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_photonics import space_comb, space_dynamic as dyn, space_paths as sp


def cli(job):
    return json.loads(subprocess.check_output(
        [sys.executable, "-BI", "-m", "os_photonics.space_dynamic"],
        input=json.dumps(job), text=True))


# Use a native two-depth shadow. One central sample and then its two
# neighbours are removed. The second cut mixes oblique orders back into DC.
source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
mask = b.beam_dump("X", position=(.024, 0, 0), axis=(1, 0, 0), radius_mm=.00029)
scene = ProjectSnapshot(components=(source, mask), observations=(sensor,))
project = scene.model_dump(mode="json", by_alias=True)
project["components"][1]["surfaces"] = [dict(
    geometry="sag", origin_mm=[0, 0, 0], normal=[0, 0, 1], u_axis=[1, 0, 0],
    aperture=dict(shape="circle", radius_mm=.00029), curvature_per_mm=2000.,
    conic=-1., surface_id="dump", interaction=dict(kind="absorber"))]
mode = np.zeros((1, 1, 5, 2), complex)
mode[..., 0] = 1/np.sqrt(5)
launch = sp._pairs(mode)
channel = dict(source="A", observation="D", wavelength_nm=600, pitch_nm=200,
               vector=True, angular_delays=True, max_delay_fields=4, mask_slices=4,
               discovery=dict(max_hits=1, max_reflections=0, pixel_masks=True),
               project=project, launch=launch, collect=launch,
               routing=sp._pairs(np.array([[.4j], [.5]])))
job = dyn.example()
job["bench"] = space_comb.bench(channels=[channel])
job["windows"].append(dict(job["windows"][0], gate_s=[0., 2e-13]))
out = cli(job)
assert out == dyn.solve(**job)
assert out["status"] == "solved" and out["gates"][1]["energy_J"] == 0.
assert abs(out["budget"]["residual_J"]) < 1e-27
assert all(v >= 0 for k, v in out["budget"].items() if k != "residual_J")
# Analytic Fourier amplitudes, including angular group delay and FIR.
branches = [(t+s, a*f) for t, a in [
    (.06/sp.C, .48), ((.06+.25*.00004)/sp.C,
                      4*np.cos(2*np.pi/5)/25*np.exp(-2j*np.pi*.2*.00004/.0006))]
            for s, f in [(0., .6), (5e-14, .4j)]]
switch, stop = 4e-13, 1e-12


def drive(t):
    if t < 0.:
        return 0.
    feedback = .4j*sum(a*drive(t-d) for d, a in branches)
    return .6*(1+feedback) if t < switch else .3j*feedback


cuts = {0., switch, stop}
for _ in range(5):
    cuts |= {x+d for x in cuts for d, _ in branches if x+d < stop}
cuts = sorted(cuts)
expected = sum((hi-lo)*abs(.5*sum(a*drive((lo+hi)/2-d) for d, a in branches))**2
               for lo, hi in zip(cuts, cuts[1:]))
np.testing.assert_allclose(out["gates"][0]["energy_J"], expected, rtol=2e-12, atol=0.)
np.testing.assert_allclose(out["budget"]["read_J"], expected, rtol=2e-12, atol=0.)
print("native sag gate", expected, out["products"], out["budget"])

# RC excitation before any branch returns. The second launch responds
# to the updated junction, not the temperature at the end of frame two.
short = dyn.example()
short.update(thermal=dict(initial_K=300, bath_K=300, capacity_J_K=1e-14,
                          conductance_W_K=.1, heat_fraction=.5),
             frames=[dict(end_s=t, source=[[[1, 0]]]) for t in [1e-13, 2e-13]],
             windows=[])
hot = dyn.solve(**short)
rise = .28*.5/.1*(1-np.exp(-1))
np.testing.assert_allclose(hot["history"][1]["held_K"]-300, rise, atol=1e-13)
np.testing.assert_allclose(hot["history"][1]["carriers"][0]["launch"][0],
                           [.6-.1*rise/10, 0.], atol=1e-14)
print("thermal rise", rise)
short["thermal"]["conductance_W_K"] = 0
short["thermal"]["capacity_J_K"] = 1e-16
gap = dyn.solve(**short)
assert gap["status"] == "uncovered_temperature" and gap["through_s"] == 1e-13

# Two equal readouts without return. Integrate beat analytically.
two = dyn.example()
bench = two["bench"]
bench["windows"] *= 2
bench["comb"][0]["taps"][0]["matrix"] = [[[0., 0.]], [[1., 0.]]]
bench["comb"].append(dict(bench["comb"][0], wavelength_nm=600.4))
two.update(couplers=[sp._pairs(np.stack([np.eye(2)]*2))]*2, filters=None,
           frames=[dict(end_s=stop, temperature_K=300, source=[[[1, 0]]]*2)],
           windows=[dict(gate_s=[0., stop], analyzers=[[[1, 0]]]*2)])
res = dyn.solve(**two)
omega = 2*np.pi*sp.C*1e6*(1/600-1/600.4)
start = 2e-13
beat = 2*(np.sin(omega*stop)-np.sin(omega*start))/omega
np.testing.assert_allclose(res["gates"][0]["beat_J"], beat, atol=1e-26, rtol=1e-11)
np.testing.assert_allclose(res["budget"]["in_flight_J"], 2*start, rtol=1e-13)
print("beat", beat)
assert dyn.solve(**dict(job, max_products=1))["status"] == "unresolved_budget"
cut = dyn.solve(**dict(job, max_products=out["setup_products"]*2))
assert 0 < cut["through_s"] < stop and abs(cut["budget"]["residual_J"]) < 1e-27
assert cut["status"] == "unresolved_budget" and "gates" not in cut
bad = deepcopy(job)
bad["filters"][0][1]["delay_s"] = -1e-15
with np.testing.assert_raises_regex(ValueError, "negative filter"):
    dyn.solve(**bad)
bad = deepcopy(job)
bad["couplers"][0][1][0][0] = [2, 0]
with np.testing.assert_raises_regex(ValueError, "active junction"):
    dyn.solve(**bad)

# A two-mode return reaches the hot switch exactly at a frame boundary.
# The second traversal must apply the FIR before propagation and route
# through the new launch block, not the block at emission.
pair = dyn.example()
basis = sp._pairs(np.eye(2).reshape(2, 1, 1, 2))
F = np.array([[0, 1j], [1, 0]])
B = np.diag([.2, .5j])
D = np.diag([.4j, .3])
U = np.array([[1, 1], [1, -1]])/np.sqrt(2)
X = np.block([[np.zeros((2, 2)), U], [U, np.zeros((2, 2))]])
dt = 1e-13
pair.update(bench=dict(windows=[dict(modes=basis)]*2,
                       comb=[dict(wavelength_nm=600, taps=[dict(
                           delay_s=dt, matrix=sp._pairs(np.vstack([B, D])))])]),
            filters=[[dict(delay_s=0., matrix=sp._pairs(F))]],
            couplers=[sp._pairs(np.stack([np.eye(4), X]))],
            frames=[dict(end_s=dt, temperature_K=300, source=[[[1, 0], [0, 0]]]),
                    dict(end_s=3*dt, temperature_K=310, source=[[[0, 0], [0, 0]]])],
            windows=[])
pair_out = dyn.solve(**pair)
last = np.array(pair_out["history"][-1]["carriers"][0]["read"])@[1, 1j]
np.testing.assert_allclose(last, (D@F@U@B@F)[:, 0], atol=1e-14)
