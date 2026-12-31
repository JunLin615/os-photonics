"""Independent linear superposition at the final shared temperature."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import yee_feedback, yee_volume

cmd = [sys.executable,"-BI","-m","os_photonics.yee_volume","--band"]
job = json.loads(subprocess.check_output(cmd+["--example"]))
result = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
assert result["status"]=="converged"
last = result["history"][-1]
print(last)
assert last["bin_layers"][0][0]["epsilon_r"][0]>3
assert last["bin_layers"][1][0]["epsilon_r"][0]<2.9
# Rebuild the final hot banks, drive the second by an explicit loaded
# current, then solve each thermal problem in isolation.
rise = 0.
total = 0.
for i,b in enumerate(job["bins"]):
    case = dict(b["case"],layers=last["bin_layers"][i])
    if "network" in b:
        terminal = yee_feedback.loaded(case=case,windows=[],**b["network"])
        weights = terminal["mixtures"]["loaded"]
        np.testing.assert_allclose(result["bins"][i]["power"]["source_W"],
            terminal["feedback"]["device_deficit_J_Hz"]*b["bandwidth_Hz"]*job["repetition_Hz"],rtol=1e-12)
    else:
        weights = b["weights"]
    params = {k:v for k,v in job.items() if k!="bins"}
    params.update(max_steps=1)
    single = yee_volume.steady(case=case,weights=weights,bandwidth_Hz=b["bandwidth_Hz"],
                               laws=b["laws"],**params)
    assert single["status"]=="unresolved"
    rise += np.array(single["thermal"]["temperature_K"])-300
    total += np.array(single["mapping"]["grid"]["generation_W_m3"])
np.testing.assert_allclose(total,result["mapping"]["grid"]["generation_W_m3"],rtol=1e-12)
np.testing.assert_allclose(rise,np.array(result["thermal"]["temperature_K"])-300,atol=2e-10,rtol=1e-10)
b["laws"][0]["valid_K"][1] = 300.01
blocked = yee_volume.band(**job)
assert blocked["status"]=="outside_temperature_range" and blocked["failed_bin"]==1
b["case"]["pitch_nm"] += 1
with np.testing.assert_raises(ValueError):
    yee_volume.band(**job)
b["case"]["wavelength_nm"] = job["bins"][0]["case"]["wavelength_nm"]
with np.testing.assert_raises_regex(ValueError,"distinct"):
    yee_volume.band(**job)
