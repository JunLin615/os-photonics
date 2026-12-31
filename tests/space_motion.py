"""Synthetic moving optical bench, independent arrival and gate checks."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_optics.contracts.materials import PowerSeriesMaterial
from os_photonics import space_motion as motion
from os_photonics import space_network as net

C = 299792458000
cmd = [sys.executable, "-BI", "-m", "os_photonics.space_motion"]
job = motion.example()
assert job == json.loads(subprocess.check_output(cmd+["--example"]))
r = motion.solve(**job)
assert r == json.loads(subprocess.check_output(cmd, input=json.dumps(job), text=True))
assert r["status"] == "solved" and r["budget"]["in_flight_J"] > 0
assert max(abs(x) for x in r["thermal"]["residual_J"]) < 1e-25
assert abs(r["budget"]["flight_check_J"]) < 1e-26
assert abs(r["budget"]["residual_J"]) < 1e-26
for k, geom in enumerate(r["geometry"]):
    for forward, reverse in geom["paths"]:
        a, btemp = geom["held_K"]
        np.testing.assert_allclose([forward["delays_s"][0], reverse["delays_s"][0]],
                                   [(.063+k*.0001+(btemp-300)*2e-5)/C,
                                    (.087+k*.0002+(a-300)*1e-5)/C], atol=0, rtol=1e-13)
print("two-color loop", r["budget"], r["gates"])

# Static limit, including recirculating hot reflection.
old = net.example()
expected = net.solve(**old)
old["motion_mm_K"] = [np.zeros((3, 2)).tolist()]
for frame in old["frames"]:
    frame["offset_mm"] = [[0, 0, 0]]
actual = motion.solve(**old)
assert actual["status"] == "solved", actual["status"]
np.testing.assert_allclose(actual["temperature_K"], expected["temperature_K"], atol=1e-12, rtol=0)
np.testing.assert_allclose(actual["gates"][0]["energy_J"], expected["gates"][0]["energy_J"],
                           atol=0, rtol=1e-12)
assert motion.solve(**dict(job, max_products=1))["status"] == "unresolved_budget"
bad = deepcopy(job)
bad["frames"][1]["offset_mm"][0][0] = -.001
overlap = motion.solve(**bad)
assert overlap["status"] == "unresolved_overlap" and "gates" not in overlap
assert overlap["squared_gain_bound"] > 1.99
print("overtaking", overlap["through_s"], overlap["squared_gain_bound"])

# Illuminate a moving detector through glass. No reverse launch. The receiver
# is warmed independently during flight, so using emission-time gain fails.
case = deepcopy(job)
duration = .015/C
stop = .16/C
case.update(links=[], windows=[dict(gate_s=[0, stop], analyzers=[[[1, 0]], [[1, 0]]])])
case["frames"] = [dict(end_s=end, source=[[[int(i < 2), 0], [0, 0]],
                                            [[0, .4*int(i < 2)], [0, 0]]],
                       offset_mm=[[0 if i == 0 else .0003, 0, 0], [0, 0, 0]])
                  for i, end in enumerate([duration, 2*duration, stop])]
case["zones"][1]["bath_K"] = 305
for c in case["carriers"]:
    wave = c["wavelength_nm"]
    source = b.laser("A", wavelength_nm=wave, position=(0, 0, 0))
    glass = b.window("P", material="G", position=(.03, 0, 0), thickness_mm=.012,
                     clear_radius_mm=.1)
    law = PowerSeriesMaterial(material_id="G", valid_wavelength_nm=(400, 800),
                              coefficients=(2.25,), exponents=(0,), absorption_coefficient_per_mm=0.)
    sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
    scene = ProjectSnapshot(components=(source, glass), observations=(sensor,), materials=(law,))
    c["paths"][0]["channel"].update(project=scene.model_dump(mode="json", by_alias=True),
                                     discovery=dict(max_hits=4, max_reflections=2))
    for i, node in enumerate(c["interfaces"]):
        node.pop("sheet")
        matrix = np.zeros((2, 3, 2))
        matrix[:, 1, 0] = [1, 1] if i == 0 else [.4, .9]
        node["matrix"] = net._pairs(matrix)
out = motion.solve(**case)
assert out["status"] == "solved", out["status"]
assert len(out["geometry"][0]["paths"][0][0]["branches"]) == 2
gain = .4+.05*5*(-np.expm1(-2*duration*.1/2e-13))
energy = 0.
waves = np.array([600., 603.])
omega = 2*np.pi*C*1e6/waves
for k in range(2):
    shift = k*.0003+2e-5*5*(-np.expm1(-k*duration*.1/2e-13))
    for passes in (1, 3):
        length = .048+shift+.012*passes*1.5
        start = k*duration+length/C
        f = gain*.96*.2**(passes-1)*np.exp(1j*omega*length/C)*np.array([1, .4j])
        # Integrate the optical beat by its endpoint antiderivative.
        rate = -1j*(omega[0]-omega[1])
        energy += duration*np.vdot(f, f).real+2*(f[0]*f[1].conjugate()*(
            np.exp(rate*(start+duration))-np.exp(rate*start))/rate).real
        for i in range(2):
            packet, = [p for p in out["flights"] if p["frame"] == k and p["carrier"] == i
                       and abs(p["arrival_s"][0]-start) < 1e-24]
            np.testing.assert_allclose(packet["arrival_s"], [start, start+duration], rtol=1e-13, atol=0)
np.testing.assert_allclose(out["gates"][0]["energy_J"], energy, rtol=1e-11, atol=0)
assert abs(out["budget"]["in_flight_J"]) < 1e-26
print("moving plate readout", energy, out["gates"][0])
