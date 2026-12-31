"""Installed coupled workflows through stdin, including partial coverage."""
import json
import subprocess
import sys
from os_photonics import workflow

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("external_return","beat","carriage"):
    job = json.loads(subprocess.check_output(cli+["--example",name]))
    assert job==json.loads(json.dumps(workflow.example(name)))
    if name=="carriage":
        job["steps"][0]["arguments"]["receiver"]["lines"][0]["frequency_Hz"] = "195e12"
    answer = json.loads(subprocess.check_output(cli,input=json.dumps(job).encode()))
    assert answer["status"]=="completed"
    r = answer["results"]
    print(name,r["status"])
    if name=="beat":
        assert r["status"]=="solved" and r["interference_J"]>0
        assert r["readout"]["above_threshold"][0]==[False,True,None,False,False]
    elif name=="external_return":
        assert r["status"]=="computed" and r["state"]["node_K"]
        ledger = r["history"][0]["ledger"]
        assert ledger["mapped_W"]>0 and ledger["omitted_W"]>0
        assert ledger["lines"][0]["ports"]["returned_W"]>0
    else:
        assert r["status"]=="incomplete" and not r["steps"]
        assert r["attempt"]["mapping"]["uncovered_incident_W"]==9e-6

# The three independently composable operations also accept plain JSON.
def invoke(op,**kwargs):
    job = dict(steps=[dict(id="value",call=op,arguments=kwargs)],
               outputs={"$result":["value"]})
    return json.loads(subprocess.check_output(cli,input=json.dumps(job).encode()))["results"]


stop = invoke("hybrid_dynamic.advance",x_m=0.,velocity_m_s=1.,duration_s=1.,
              mass_kg=2.,spring_N_m=0.,damping_Ns_m=0.,force_N=1.,friction_limit_N=5.)
assert stop["arrest"] and stop["duration_s"]==.5
shift = invoke("hybrid_dynamic.transport",grid=dict(shape=[2,1,1],spacing_m=[1,1,1]),
               displacement_m=[[1,0]],temperature_K=[300,320],capacity_J_K=[1,1],inlet_K=290)
assert shift["temperature_K"]==[290,300] and shift["unmapped_J"]==320
threshold = invoke("space_beat.calibrate",samples=[dict(temperature_K=[[300]],charge_C=[[1e-14]],
                   tripped=[[True]])],slope_C_K=[[0]],read_K=[[301]])
assert threshold["lower_open_C"]==[[None]] and threshold["upper_closed_C"]==[[1e-14]]
