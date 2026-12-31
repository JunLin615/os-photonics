"""Installed moving scatterer equilibrium, optical moments and thermal refinement."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import yee_assembly

cmd = [sys.executable,"-BI","-m","os_photonics.yee_assembly","--steady"]
job = json.loads(subprocess.check_output(cmd+["--example"]))
out = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
assert out["status"]=="converged"
state = out["endpoint"]
residual = max(abs(np.subtract(state["temperature_K"],out["thermal"]["temperature_K"])))
assert residual==out["history"][-1]["residual_K"]<=job["tolerance_K"]
assert out["proposal"]["temperature_K"]==out["thermal"]["temperature_K"]
# Independent rear face sum for the mixed grid, insulated other faces.
dx,dy,dz = job["grid"]["spacing_m"]
rear = np.array(out["thermal"]["temperature_K"])[-25:]
flux = np.sum(rear-300)*dx*dy*1.5*2/dz
np.testing.assert_allclose(flux,out["mapping"]["mapped_W"],rtol=1e-9)
print("equilibrium",residual,flux,state["cell_K"])
# Each translated conductivity contribution has its original integral
# and first moment, including fractions that cross into the next plane.
current = np.zeros((4,3,3))
target = np.zeros_like(current)
for cell in out["bins"][0]["cells"]:
    current += np.r_[1,cell["ijk"]][:,None,None]*np.array(cell["sigma_S_m"])
assert len(out["bins"][0]["cells"])==4
for i,c in enumerate(job["bins"][0]["case"]["cells"]):
    displacement = np.array(state["mechanics"]["displacement_field"]["sites"][i]["delta_nm"])
    assert displacement[2]>0
    sigma = c["sigma_S_m"] if i==0 else 3000*np.eye(3)
    target += np.r_[1,c["ijk"]+displacement/50][:,None,None]*sigma*(1+.02*(state["cell_K"][i]-300))
np.testing.assert_allclose(current,target,rtol=1e-13)

frozen = dict(job,max_steps=1,initial_K=state["temperature_K"],transport=False)
fixed = yee_assembly.steady(**frozen)
difference = fixed["mapping"]["vacuum_W"]-out["mapping"]["vacuum_W"]
print("fixed minus moved W",difference)
assert abs(difference)>1e-18
check = yee_assembly.steady(**dict(job,max_steps=1,relaxation=1e-9))
assert check["status"]=="unresolved" and check["history"][0]["residual_K"]>.1
# Drive, cool. Retain identical duty at the two substeps and verify
# integrated optical power changes against the thermal storage and bath.
pulse = dict(yee_assembly.example(),transport=True,times_s=[0,1e-7,4e-7],power_scale=[[1,0],[0,0]])
study = yee_assembly.refine(**pulse)
assert study["status"]=="computed"
for i,delta in enumerate(study["comparison"]):
    steps = study["fine"]["intervals"][2*i:2*i+2]
    coarse = study["coarse"]["intervals"][i]
    diff = delta["fine_minus_coarse"]
    duration = coarse["end_s"]-coarse["start"]["time_s"]
    mapped = (sum(s["mapping"]["mapped_W"] for s in steps)/2-coarse["mapping"]["mapped_W"])*duration
    np.testing.assert_allclose(diff["mapped_J"],mapped,rtol=1e-10)
    assert abs(mapped-diff["stored_J"]-diff["environment_J"])<1e-25
    assert delta["max_abs_K"]>0
    print(delta["time_s"],delta["max_abs_K"],mapped)
assert study["comparison"][0]["fine_minus_coarse"]["mapped_J"]!=0
