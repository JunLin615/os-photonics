"""Native finite feedback versus direct time-domain path enumeration."""
import itertools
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
project = ProjectSnapshot(components=(source, mask), observations=(sensor,))
project = project.model_dump(mode="json", by_alias=True)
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
               routing=sp._pairs(np.array([[.1j], [.3]])))
single = comb.bench(channels=[channel])
wait = 1e-14
job = dict(bench=single, max_returns=2, max_products=10000, loop_delays_s=[wait])
bench = json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_comb", "--echoes"],
    input=json.dumps(job), text=True))
assert comb.echoes(**job) == bench
assert bench["comb"][0]["single_pass"] == single["comb"][0]
with np.testing.assert_raises_regex(ValueError, "max_products"):
    comb.echoes(**dict(job, max_products=1))
with np.testing.assert_raises_regex(ValueError, "negative loop"):
    comb.echoes(**dict(job, loop_delays_s=[-wait]))

# First screen removes one sample, second removes two at +/-1. DC
# receives 4/5*3/5 directly and two converted +/-1 contributions.
delays = [.06/sp.C, (.06+.25*.00004)/sp.C]
a = [.48, 4*np.cos(2*np.pi/5)/25*np.exp(-2j*np.pi*.2*.00004/.0006)]
paths = []
for order in range(3):
    for indices in itertools.product(range(2), repeat=order+1):
        paths.append((sum(delays[i] for i in indices)+order*wait,
                      .3*(.1j)**order*np.prod([a[i] for i in indices])))
stop = 1e-12
cuts = sorted({0., stop, *(t for t, _ in paths)})
expected = sum((hi-lo)*abs(sum(z for t, z in paths if t <= lo))**2
               for lo, hi in zip(cuts, cuts[1:]))
history = [dict(time_s=stop, bench=dict(emitted=[[1, 0], [0, 0]]))]
windows = [dict(gate_s=[0., stop], analyzers=[[[1, 0]]])]
energy = comb.gates(bench=bench, history=history, windows=windows)[0]["energy_J"]
np.testing.assert_allclose(energy, expected, rtol=1e-12)
tail = .3*sum(a)*(.1j*sum(a))**3/(1-.1j*sum(a))
bound = bench["comb"][0]["omitted_gain_bound"]
assert abs(tail) <= bound
print("finite gate", energy, "CW tail", abs(tail), "bound", bound)

# Noncommuting two-mode loops. Compare the summed impulse responses at
# a fixed detuning to a finite polynomial of the frequency response.
two = sp._pairs(np.vstack([mode, mode[..., ::-1]]))
A = np.array([[.1, .12j], [0., .05], [.13, 0], [0, .1]])
B = np.array([[.03, 0], [.09, -.08j], [.05, -.06], [.01j, .07]])
assert np.linalg.norm(A[:2]@B[:2]-B[:2]@A[:2]) > .01
scene = dict(windows=[dict(modes=two)]*2, comb=[dict(wavelength_nm=600,
             taps=[dict(delay_s=t, matrix=sp._pairs(z)) for t, z in zip(delays, [A, B])])])
expanded = comb.echoes(**dict(job, bench=scene, max_returns=4))
w = 2e13
op = sum(z*np.exp(1j*w*t) for t, z in zip(delays, [A, B]))
expected = op[2:]@sum(np.linalg.matrix_power(op[:2]*np.exp(1j*w*wait), i) for i in range(5))
actual = sum((np.array(t["matrix"])@[1, 1j])*np.exp(1j*w*t["delay_s"])
             for t in expanded["comb"][0]["taps"])
np.testing.assert_allclose(actual[:2], 0.)
np.testing.assert_allclose(actual[2:], expected, atol=1e-14)
print("noncommuting error", np.linalg.norm(actual[2:]-expected))
