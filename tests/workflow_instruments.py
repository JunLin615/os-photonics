"""Exercise installed instrument contracts from JSON and Python."""
import json
import subprocess
import sys

from os_photonics import workflow

cli = [sys.executable,"-BI","-m","os_photonics.workflow"]
for name in ("flight","impact","pixel"):
    job = json.loads(subprocess.check_output(cli+["--example",name]))
    assert job==json.loads(json.dumps(workflow.example(name)))
    args = job["steps"][0]["arguments"]
    if name=="impact":
        args["receiver"]["lines"][0]["frequency_Hz"]="195e12"
    if name=="flight":
        args["delay_steps"] = 1
        for interval in args["intervals"]:
            interval["steps"] = 1
    answer = json.loads(subprocess.check_output(cli,input=json.dumps(job).encode()))
    assert answer["status"]=="completed"
    r = answer["results"]
    print(name,r["status"])
    if name=="flight":
        energy = r["energy"]
        print(energy)
        assert r["status"]=="computed" and energy["in_flight_J"]>0
        assert r["sampling"]["delay_s"]==args["step_s"]
        assert energy["omitted_J"]>0 and abs(energy["residual_J"])<1e-21
        assert r["history"][2]["ledger"]["lines"][0]["ports"]["arrival_W"]>0
    elif name=="impact":
        assert r["status"]=="incomplete" and not r["steps"]
        mapping = r["attempt"]["mapping"]
        assert mapping["uncovered_incident_W"]==9e-6 and sum(mapping["covered_heat_W"])>0
    else:
        assert r["status"]=="solved" and r["detector_J"]>0
        assert r["feedback"][-1]["max_change_nm"]<=args["pixel"]["tolerance_nm"]
        print(r["detector_J"],r["readout"]["above_threshold"])

# A separately acquired threshold can be evaluated at a computed temperature.
job = dict(steps=[
    dict(id="shift",call="hybrid_impact.transport",arguments=dict(
        grid=dict(shape=[2,1,1],spacing_m=[1.,1.,1.]),displacement_m=[[.5,0.]],
        temperature_K=[310.,300.],inlet_K=300.,
        materials=[dict(fraction=[1.,1.],capacity_J_m3K=1.,k_W_mK=1.,inlet_fraction=1.)])),
    dict(id="read",call="space_pixel.calibrate",arguments=dict(confidence=.95,
        samples=[dict(temperature_K=[300.]*2,charge_C=[1e-14]*2,sigma_C=[1e-15]*2,
                      tripped=[True,False])],slope_C_K=[1e-16]*2,
        read_K={"$result":["shift","temperature_K"]}))],
    outputs={"$result":["read"]})
out = workflow.solve(**job)["results"]
assert out["lower_closed_C"][0] is out["upper_closed_C"][1] is None
