"""Installed offline composition, replay and per-job isolation."""
import json
import subprocess
import sys
from os_photonics import study, workflow
from os_photonics.utilities import guide

cmd = [sys.executable, "-I", "-m", "os_photonics.workflow"]
assert json.loads(subprocess.check_output(cmd+["--list"])) == workflow.catalog()
job = guide("workflow")["example"]
assert json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode())) == workflow.solve(**job)
job["steps"].append(dict(id="grid",call="space_grid.partition",arguments=dict(
    boxes={"$result":["heat","boxes"]},materials=["core"],target=dict(frame="bench",
    origin_m=[0,-1e-7,1e-7],spacing_m=[3e-7,2e-7,2e-7],shape=[1]*3))))
job["outputs"] = {"power":{"$result":["grid","owned_W"]}}
saved = study.record(dict(utility="workflow",arguments=job),source="synthetic")
assert abs(saved["result"]["results"]["power"]-2e-6)<1e-19
assert study.replay(saved,atol=0,rtol=0)["matches"]
film = dict(steps=[dict(id="film",call="film_tensor.solve",arguments=dict(
    wavelength_nm=600,layers=[dict(n_u=2,n_v=1.5,n_z=1.6,axis_deg=45,thickness_nm=90)]))],
    outputs={"$result":["film","resolved"]})
cases = [dict(job,outputs={"$result":["missing"]}),dict(steps=[dict(id="x",call="os.getcwd")]),film]
lines = subprocess.check_output(cmd+["--jsonl"],text=True,input="\n".join(map(json.dumps,cases)))
a,b,c = map(json.loads, lines.splitlines())
assert not a["ok"] and not b["ok"] and c["result"]["results"] is True
print(saved["result"],c)

# Reuse one actual six-component eigensolve in both segments.
box = {"$result":["modes"]}
pec = dict(wavelength_nm=1550,index_grid=[[1.5]*5]*4,spacing_nm=250,count=3)
path = dict(boxes=[box,box],modes=["TE10"],corners=[dict(pitch_nm=50,shape=[32,28])],
            up=[0,1,0],points_nm=[[0,0,0],[0,0,1000],[350,250,2100]],incident=[[1,0],[0,0]])
batch = dict(steps=[dict(id="modes",call="kernel.vectorchannel",arguments=pec),
                    dict(id="elbow",call="space_bend.path",arguments=path)],
             outputs={"$result":["elbow","bends",0]})
bend = json.loads(subprocess.check_output(cmd,input=json.dumps(batch).encode()))["results"]
assert bend["omitted_W"] > 0 and bend["unmatched_W"] > 0
print(bend["omitted_W"],bend["unmatched_W"])
