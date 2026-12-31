"""Independent sheet recursion, common/differential thermal modes and delayed taps."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_photonics import space_network as net

cmd = [sys.executable, "-BI", "-m", "os_photonics.space_network"]
job = net.example()
assert json.loads(subprocess.check_output(cmd+["--example"])) == job
out = net.solve(**job)
assert out == json.loads(subprocess.check_output(cmd, input=json.dumps(job), text=True))
assert out["status"] == "solved"

# Each native path spans exactly 100 wavelengths. Update the two sheet
# boundary conditions and integrate the heat in sum and difference form.
dt = .06/299792458000
x = y = a = b = energy = 0.
heat = np.zeros(2)
for k in range(6):
    L, R = 1+.2*x, 1+.2*y
    source = int(k < 3)
    left = 2*(source+b)/(2+L)
    right = 2*a/(2+R)
    watts = np.array([L*left**2, R*right**2])
    heat += dt*watts
    energy += dt*right**2
    h, = [s for s in out["history"] if s["start_s"] <= (k+.5)*dt < s["end_s"]]
    np.testing.assert_allclose(h["heat_W"], watts, atol=1e-14, rtol=1e-12)
    np.testing.assert_allclose(h["held_K"], [300+x, 300+y], atol=2e-13, rtol=0)
    a, b = left-b, right-a
    common = np.exp(-dt*.1/2e-13)
    diff = np.exp(-dt*.5/2e-13)
    u = (x+y)*common+(1-common)*sum(watts)/.1
    v = (x-y)*diff+(1-diff)*(watts[0]-watts[1])/.5
    x, y = (u+v)/2, (u-v)/2
np.testing.assert_allclose(out["temperature_K"], [300+x, 300+y], rtol=0, atol=2e-13)
np.testing.assert_allclose(out["thermal"]["absorbed_J"], heat, rtol=2e-12)
np.testing.assert_allclose(out["thermal"]["residual_J"], 0, atol=1e-25)
np.testing.assert_allclose(out["budget"]["in_flight_J"], dt*(a*a+b*b), rtol=1e-11)
np.testing.assert_allclose(out["gates"][0]["energy_J"], energy, rtol=1e-12)
assert abs(out["budget"]["residual_J"]) < 1e-26
print("sheet recurrence", energy, heat, out["temperature_K"], out["budget"])

# Two orthogonal loss channels at the first splitter and a delayed gate.
# Leave a known, uncharacterized deficit on the incident path.
case = deepcopy(job)
carrier = case["carriers"][0]
A = np.array([[0, 0], [.5, 0], [.3j, 0], [.4, 0]])
node = carrier["interfaces"][0]
node.pop("sheet")
node.update(matrix=net._pairs(np.stack([A, A])), absorb=[0, 1])
carrier["paths"][0]["filters"] = [dict(delay_s=dt/2, matrix=[[[0, 1]]])]
case["windows"][0]["gate_s"] = [0, dt*1.49]
case["links"] = []
for zone in case["zones"]:
    zone["conductance_W_K"] = 0
r = net.solve(**case)
assert r["gates"][0]["energy_J"] == 0
np.testing.assert_allclose(r["history"][0]["heat_W"], [.09, .16], atol=1e-15)
np.testing.assert_allclose(r["history"][0]["end_K"], 300+np.array([.09,.16])*dt/2e-13)
assert r["budget"]["unassigned_J"] >= 1.49*dt
np.testing.assert_allclose(r["thermal"]["stored_J"], r["thermal"]["absorbed_J"], rtol=1e-12)
print("FIR and split absorption", r["budget"])
bad = deepcopy(case)
bad["carriers"][0]["interfaces"][0]["matrix"][1][2][0] = [1, 0]
with np.testing.assert_raises_regex(ValueError, "active interface"):
    net.solve(**bad)
bad = deepcopy(job)
bad["carriers"][0]["paths"][0]["emit"] = ["out"]
with np.testing.assert_raises_regex(ValueError, "distinct named"):
    net.solve(**bad)
bad = deepcopy(job)
bad["zones"][0]["capacity_J_K"] = 1e-15
bad["carriers"][0]["interfaces"][0]["temperature_K"] = [300, 300.1]
gap = net.solve(**bad)
assert gap["status"] == "uncovered_temperature" and gap["through_s"] == dt
cut = net.solve(**dict(job, max_products=6))
assert cut["status"] == "unresolved_budget" and cut["through_s"] == dt
assert "gates" not in cut and "gates" not in gap
small = net.solve(**dict(job, max_products=1))
assert small["status"] == "unresolved_budget" and small["setup_lower_bound"] == 2
