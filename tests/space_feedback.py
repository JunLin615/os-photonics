"""Two hot film patches. Check coherent cavity closure by dense elimination."""
import json
import subprocess
import sys

import numpy as np

from os_photonics import space_feedback, film_array, space_field, film_tensor, film_feedback

cmd = [sys.executable,"-BI","-m","os_photonics.space_feedback"]
job = space_feedback.example()
raw = subprocess.check_output(cmd+["--example"])
assert json.loads(raw) == job
result = json.loads(subprocess.check_output(cmd, input=raw))
assert result["status"] == "converged"
row = result["history"][0]
hot = row["film"]["patches"]
cold = film_array.solve(**job["film"])["patches"]
assert abs(hot["left"]["temperature_K"][0]-cold["left"]["temperature_K"][0]) > .01
print("left K open/closed", cold["left"]["temperature_K"],hot["left"]["temperature_K"],
      row["residuals_sqrt_W"])
# At the final temperatures, derive the rear response independently of
# iteration by inverting the coupled four-mode feedback system.
bench = dict(job["bench"], iteration=None, drive=[[0,0]]*6)
s = (np.array(space_field.solve(**bench)["S"])@[1,1j])[:4,:4]
r = np.zeros_like(s)
launch = np.zeros(4, complex)
film = job["film"]
_, layer = next(film_feedback._segments(film["layers"],film["process"]))
for k,name in enumerate(("left","right")):
    part = film_feedback._hot(layer, hot[name]["temperature_K"][0]-300, 600)
    state = film["patches"][name]["states"][0]
    op = np.array(film_tensor.solve([part], **state)["S"])@[1,1j]
    section = slice(2*k,2*k+2)
    r[section,section] = op[2:,2:]
    launch[section] = op[2:,:2]@(np.array(state["incident"][:2])@[1,1j])
expected = np.linalg.solve(np.eye(4)-s@r,s@launch)
actual = np.vstack([x["fields"][0]["incident"][2:] for x in hot.values()])@[1,1j]
np.testing.assert_allclose(actual, expected, atol=2e-11, rtol=0)
assert space_feedback.solve(**dict(job,max_passes=1))["status"] == "unresolved_feedback"
job["film"]["transient"] = dict(capacity_J_m3K=[1e6],frames=[
    dict(steps=2,step_s=2e-6,power_scale=dict(left=1,right=1)),
    dict(steps=1,step_s=2e-6,power_scale=dict(left=0,right=0))])
pulse = space_feedback.solve(**job)
assert pulse["status"] == "converged"
temp = [x["film"]["patches"]["left"]["temperature_K"][0] for x in pulse["history"]]
assert temp[1] > temp[0] > 300 and 300 < temp[2] < temp[1]
assert pulse["history"][-1]["bench"]["net_drive_W"] == 0
print("pulse K", temp)
