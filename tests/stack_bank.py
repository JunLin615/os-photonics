"""Compare a delayed source history with offline coherent reillumination."""
import json
import subprocess
import sys
from unittest.mock import patch

import numpy as np
from os_photonics import yee_stack, yee_current, workflow
from os_photonics.yee3d import C

cmd = [sys.executable,"-BI","-m","os_photonics.yee_stack"]
case = yee_stack.example()
windows = case.pop("windows")
windows.append(dict(index=-4,first=[-1,-2],shape=[3,2]))
bank = json.loads(subprocess.check_output(cmd+["--freeze"],input=json.dumps(case).encode()))
dt = case["pitch_nm"]*1e-9*case["courant"]/C
phase = np.exp(2j*np.pi*C*dt/(case["wavelength_nm"]*1e-9))
mix = dict(delayed=dict(y=[phase.real,phase.imag],x=[1,0]))
job = dict(bank=bank,mixtures=mix,windows=windows)
result = json.loads(subprocess.check_output(cmd+["--illuminate"],input=json.dumps(job).encode()))
with patch.object(yee_current,"_inputs",side_effect=AssertionError):
    assert yee_stack.illuminate(**job)==result
d = case.pop("excitations")
for row in d["y"]:
    assert row["J_A_m2"][-1]==0
    row["J_A_m2"] = [0.]+row["J_A_m2"][:-1]
other = yee_stack.solve(**case,excitations=dict(delayed=d["x"]+d["y"]),windows=windows)
for key,value in result["energy"]["delayed"].items():
    if key!="relative_residual":
        ref = other["energy"]["delayed"][key]
        np.testing.assert_allclose(value,ref,atol=1e-50,rtol=1e-11)
for a,b in zip(result["windows"],other["windows"]):
    for label in ("signal","reference"):
        for k,v in a["delayed"][label].items():
            baseline = np.asarray(b["delayed"][label][k])
            assert np.linalg.norm(np.asarray(v)-baseline) < 1e-12*np.linalg.norm(baseline)
print(result["energy"])
with np.testing.assert_raises(ValueError):
    yee_stack.illuminate(**dict(job,mixtures={"a":{"x":[1,0]}}))
bank["payload"]["state"]["joint"][0][0][0] += 1.
with np.testing.assert_raises(ValueError):
    yee_stack.illuminate(**job)
flow = [sys.executable,"-BI","-m","os_photonics.workflow"]
raw = subprocess.check_output(flow+["--example","stratified"])
out = json.loads(subprocess.check_output(flow,input=raw))
assert out==workflow.solve(**workflow.example("stratified"))
assert out["results"]["port"]["status"]=="computed"
print(out)
