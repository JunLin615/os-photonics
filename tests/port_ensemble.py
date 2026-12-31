"""Measured-basis scenarios and a standalone coherent receiver with correlated lines."""
import json,runpy,subprocess,sys
from pathlib import Path
import numpy as np
from os_photonics import port_metric,port_receiver
data = runpy.run_path(str(Path(__file__).with_name("port_cells.py")))
args,sample = data["args"],data["sample"]
def row(i,p):
    return sample(10**15+i,[0,1,4],[0,2],p)
cases = []
for i,p in enumerate([1.,1j]):
    anchor = dict(source="synthetic",frequency_Hz=str(10**15),faces=row(0,p)["faces"])
    rows = [row(0,1.),row(1,1.)]
    rows[1]["S"] = [[[.4*(-1)**i,0]]]
    cases.append(dict(id=str(i),weight=i+1,anchor=anchor,samples=rows))
report = port_metric.ensemble(scenarios=cases,**args)
assert report["scenarios"][1]["report"]["samples"][0]["S"][0][0][0]<0
job = dict(report=report,channels=["tracked:a"],reference_planes_nm=[0],power_unit="W",
           phase="exp(-iwt)",source="synthetic",windows_s=[[0,.25],[.25,.5]],analyzer=[[1,0]],
           lines=[dict(frequency_Hz=str(10**15+i),incident=[[1,0]]) for i in range(2)])
r = json.loads(subprocess.check_output([sys.executable,"-IS",port_receiver.__file__,"--gates"],
                                     input=json.dumps(job).encode()))
delta = .32*2/np.pi
print(r["mean_W"],r["covariance_W2"])
np.testing.assert_allclose(r["mean_W"],[.32-delta/3,.32+delta/3])
np.testing.assert_allclose(r["covariance_W2"],np.array([[1,-1],[-1,1]])*8/9*delta**2)
cases[0]["samples"].pop()
bad = port_receiver.gates(**dict(job,report=port_metric.ensemble(scenarios=cases,**args)))
assert bad["status"]=="unresolved" and "covariance_W2" not in bad
