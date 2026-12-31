"""Exact cancellation of equal gates and grid discrepancies after switch-off."""
from math import pi
from os_photonics.focus_volume import assess_joint

def trace(pairs):
    return dict(status="computed",intervals=[
        dict(end_s=t,endpoint=dict(receiver_sqrt_W=[[[x,0]]])) for t,x in pairs])
arm = dict(responsivity_A_W=.5,bandwidth_Hz=1/(2*pi),noise=dict(shot=False,white_A_sqrt_Hz=.01))
read = dict(source="synthetic",line=0,receiver=0,local_sqrt_W=[1,0],detuning_Hz=0,
            gates_s=[[1,2],[1,2]],electronics=dict(arms=[arm,arm],cross_gate_noise=True))
a = dict(gate=0,channel="end_IQ_A",component=0,weight=1)
b = dict(a,gate=1,weight=-1)
job = dict(readout=read,source="synthetic",model_sqrt_W=[0,0],sigma=3,
           comparison=trace([(.5,1),(1,1),(2,0)]),
           limits=[dict(terms=[a,b],range=[-1e-10,1e-10]),dict(terms=[a],range=[.23,.24])])
result = trace([(1,1),(2,0)])
out = assess_joint(result,**job)
x,y = out["checks"]
print(x,y)
assert x["status"]=="pass" and x["noise_margin"]==0
assert y["status"]=="unresolved" and .02<y["noise_margin"]<.022
job.update(comparison=trace([(.3,.75),(1.5,1),(2,0)]))
out = assess_joint(result,**job)
assert out["time_sqrt_W"]==[.25,1.] and out["checks"][1]["time_error"]>0
assert assess_joint(result,**dict(job,comparison=dict(status="failed_step")))["status"]=="unresolved"
