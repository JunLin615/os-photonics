"""Independent pulse histories through a diffracting mask and dispersive slab."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_optics.contracts.materials import PowerSeriesMaterial
from os_photonics import space_comb as comb, space_paths as sp


source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
mask = b.beam_dump("X", position=(.024, 0, 0), axis=(1, 0, 0), radius_mm=.00008)
limits = dict(max_hits=3, max_reflections=0, pixel_masks=True)
project = ProjectSnapshot(components=(source, mask), observations=(sensor,))
route = dict(source="A", observation="D", wavelength_nm=600, pitch_nm=200,
             vector=True, angular_delays=True, max_delay_fields=2,
             project=project.model_dump(mode="json", by_alias=True))
x = np.arange(-2, 3)
mode = np.zeros((1, 1, 5, 2), complex)
mode[0, 0, :, 0] = (1+np.exp(2j*np.pi*x/5))/np.sqrt(10)
job = dict(route, field_sqrt_W=sp._pairs(mode[0]), **limits)
packet = json.loads(subprocess.check_output(
    [sys.executable, "-BI", "-m", "os_photonics.space_paths", "--discover"],
    input=json.dumps(job), text=True))
history = packet["arrivals"][0]["angular"]["histories"]
np.testing.assert_allclose([p["prior_s"] for p in history], np.array([.024, .03])/sp.C)
with np.testing.assert_raises_regex(ValueError, "max_delay_fields"):
    sp.discover(**dict(job, max_delay_fields=1))

channel = dict(route, launch=sp._pairs(mode), collect=sp._pairs(mode),
               routing=sp._pairs(np.array([[0.], [1.]])), discovery=limits)
bench = comb.bench(channels=[channel])
taps = bench["comb"][0]["taps"]
# DC and +1 start with equal amplitude. The central dark pixel removes
# one fifth of each plane wave in both receive orders, including conversion.
np.testing.assert_allclose([t["delay_s"] for t in taps], np.array([.06, .066, .069, .075])/sp.C)
np.testing.assert_allclose([np.array(t["matrix"][1][0])@[1, 1j] for t in taps],
                           [.4, -.1, -.1, .4], atol=1e-13)
energy = comb.gates(bench=bench, history=[dict(time_s=4e-13, bench=dict(emitted=[[1, 0], [0, 0]]))],
                    windows=[dict(gate_s=[0., 4e-13], analyzers=[[[1, 0]]])])[0]
expected = np.dot([.006, .003, .006, 4e-13*sp.C-.075], np.square([.4, .3, .2, .6]))/sp.C
np.testing.assert_allclose(energy["energy_J"], expected, rtol=1e-12)
print("mixed orders", [t["delay_s"] for t in taps], energy["energy_J"])

# n = 1.2 um / lambda, group index 4. The slab does not mix orders.
glass = PowerSeriesMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                            coefficients=(1.44,), exponents=(-2,), absorption_coefficient_per_mm=0.)
plate = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012, clear_radius_mm=.1)
project = ProjectSnapshot(components=(source, plate), materials=(glass,), observations=(sensor,))
channel.update(project=project.model_dump(mode="json", by_alias=True), max_delay_fields=8)
taps = comb.bench(channels=[channel])["comb"][0]["taps"]
signals = [(t["delay_s"], np.array(t["matrix"][1][0])@[1, 1j]) for t in taps]
signals = [(t, z) for t, z in signals if abs(z) > 1e-13]
cos = np.sqrt(1-.3**2)
expected = np.array([.048+.012*4, .048/.8+.012*4/cos])/sp.C
np.testing.assert_allclose([t for t, z in signals], expected, rtol=1e-12)
np.testing.assert_allclose([z for t, z in signals], 4/9*np.exp(2j*np.pi*np.array([0., 40*cos])), atol=1e-13)
print("dispersive", signals)
