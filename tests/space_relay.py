"""Native folded relay, independent optical and delayed-film checks."""
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_optics.contracts.materials import ConstantIndexMaterial
from os_photonics import space_relay as sr, film_lots, space_feedback

pairs = sr._pairs
glass = ConstantIndexMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                              refractive_index=1.5, absorption_coefficient_per_mm=0.)
source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
x, y = (1, 0, 0), (0, 1, 0)


def route(components, end, radius=None):
    obs = b.observation_plane("D", position=end, normal=x, radius_mm=radius)
    scene = ProjectSnapshot(components=(source, *components), materials=(glass,), observations=(obs,))
    return dict(wavelength_nm=600, project=scene.model_dump(mode="json", by_alias=True),
                source="A", train=[c.instance_id for c in components], observation="D")


def cli(**job):
    return json.loads(subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.space_relay"],
                      input=json.dumps(job), text=True))


plate = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012, clear_radius_mm=.01)
field = np.ones((1, 4, 2), complex)
slab = route([plate], (.06, 0, 0))
out = cli(**slab, pitch_nm=500, field_sqrt_W=pairs(field))
np.testing.assert_allclose(np.array(out["field_sqrt_W"])@[1, 1j], .96*field, atol=2e-12)
np.testing.assert_allclose(out["delay_s"], .066/299792458000, atol=1e-25)
print("flat", out["delay_s"], out["deficit_W"])

# Two s plane waves with cosine 1 and .8. The signed normal interference
# coefficient is sqrt(.8)+1/sqrt(.8), different from the envelope value 2.
u = np.arange(5)
field = np.zeros((1, 5, 2), complex)
field[0, :, 1] = 1+np.exp(2j*np.pi*u/5)
beat = sr.solve(**route([], (.003, 0, 0), .00011), pitch_nm=200, field_sqrt_W=pairs(field))
expected = 2+(np.sqrt(.8)+1/np.sqrt(.8))*np.cos(2*np.pi*u/5)
np.testing.assert_allclose(beat["normal_W"][0], expected, atol=2e-13)
np.testing.assert_allclose(beat["intercepted_W"], expected[2])
np.testing.assert_allclose(beat["intercepted_W"]+beat["outside_W"], 10.)
print("coherent stop", beat["intercepted_W"], beat["retained_W"])


def lens(name, position):
    return b.singlet_lens(name, r1_mm=.6, r2_mm=-.6, thickness_mm=.05, clear_radius_mm=.13,
                          material="G", position=position)


train = [lens("L1", (.6, 0, 0)),
         b.mirror_for_reflection("M", position=(1.2, 0, 0), d_in=x, d_out=y),
         b.mirror_for_reflection("N", position=(1.2, .6, 0), d_in=y, d_out=x),
         lens("L2", (1.8, .6, 0))]
fold = route(train, (2.4, .6, 0))
w0 = .025
grid = (np.arange(320)-159.5)*.001
r2 = grid**2+grid[:, None]**2
amp = np.exp(-r2/w0**2)
input_field = np.stack([amp, amp*0], axis=-1)
image = sr.solve(**fold, field_sqrt_W=pairs(input_field), pitch_nm=1000)
output = np.array(image["field_sqrt_W"])@[1, 1j]
width = np.sqrt(2*np.sum(r2*abs(output[..., 0])**2)/image["retained_W"])
# Independent paraxial ABCD in (height, n*slope).
q = 1j*np.pi*w0**2/.0006
for gap in (.575, 1.75):
    q += gap
    q = 1/(1/q-.5/.6)
    q += .05/1.5
    q = 1/(1/q-.5/.6)
q += .575
reference = np.sqrt(-.0006/(np.pi*(1/q).imag))
np.testing.assert_allclose(width, reference, rtol=.002)
np.testing.assert_allclose(image["retained_W"]/image["input_W"], .96**4, rtol=.001)
print("folded mm", width, reference, image["optical_length_mm"])
with np.testing.assert_raises(ValueError):
    sr.register(**dict(fold, train=["L2", "L1"]))
with np.testing.assert_raises(ValueError):
    sr.register(**dict(fold, wavelength_nm=850))

# Gaussian and odd transverse modes on a finite periodic lattice.
# Each collected component sends 1% to each return and 4% to a detector.
grid = (np.arange(128)-63.5)*.002
spot = np.exp(-(grid**2+grid[:, None]**2)/w0**2)
modes = np.stack([f[..., None]*p/np.linalg.norm(f)
                  for f in (spot, spot*grid) for p in np.eye(2)])
routing = np.vstack([.1*np.eye(2), .1*np.eye(2), .2*np.eye(2)])
bench = sr.bench(**fold, pitch_nm=2000, launch=pairs(modes), collect=pairs(modes[:2]),
                 routing=pairs(routing))
with np.testing.assert_raises(ValueError):
    sr.receive(dict(bench, wavelength_nm=601), np.zeros(6), [], 0)
with np.testing.assert_raises(ValueError):
    sr.bench(**fold, pitch_nm=2000, launch=pairs(modes), collect=pairs(modes[:2]),
             routing=pairs(6*routing))
job = film_lots.bench_example()
exposure = job["exposures"]["bench"]
options = exposure["feedback"]
options["bench"] = bench
film = dict(exposure["film"], process=dict(batch=dict(scale=1.)))
frames = [dict(steps=4, step_s=bench["relay"]["delay_s"]*.8, power_scale=dict(left=1., right=1.))]
pulse = dict(film, transient=dict(film["transient"], frames=frames))
answer = space_feedback.solve(film=pulse, **options)
assert answer["status"] == "converged"
a, b1, c, d = [h["bench"] for h in answer["history"]]
assert not np.any(a["received"]) and np.any(b1["received"])
np.testing.assert_allclose(b1["delayed_drive"], a["emitted"])
np.testing.assert_allclose(c["delayed_drive"], .25*np.array(a["emitted"])+.75*np.array(b1["emitted"]))
previous = film_lots.solve(**film_lots.example())
result = film_lots.solve(**job)
assert result["posterior"] == previous["posterior"]
assert result["status"] == "conditional"
for lot in ("A", "B"):
    low, high = result["bands"][lot+"system"]["charge_C"]
    assert high > low > 0
    print(lot, low, high, result["tables"][lot+"system"]["max_feedback_residual_sqrt_W"])
