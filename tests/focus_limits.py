"""Causal error memory after a pulse and independent field perturbations."""
from os_photonics.focus_volume import detect,assess
from math import pi,exp
from itertools import product
def signal(x):
    return dict(status="computed",intervals=[
        dict(end_s=i+1,endpoint=dict(receiver_sqrt_W=[[[s.real,s.imag]]])) for i,s in enumerate([x,0])])
read = dict(source="synthetic",line=0,receiver=0,local_sqrt_W=[1,0],detuning_Hz=0,
            gates_s=[[1,2]],electronics=dict(responsivity_A_W=.5,bandwidth_Hz=1/(2*pi)))
rule = dict(gate=0,channel="end_IQ_A",component=0,range=[.1,.4])
request = dict(readout=read,limits=[rule],source="synthetic radii",time_sqrt_W=[.1,0],model_sqrt_W=[.2,0])
expected = (1-exp(-1))*exp(-1)
for limits,status in (([.1,.4],"pass"),([.2,.4],"unresolved"),([.4,.5],"fail")):
    rule["range"] = limits
    out = assess(signal(1),**request)
    c, = out["checks"]
    assert out["status"]==status
    for tag,m in (("nominal",1),("model_error",.2),("time_error",.1)):
        assert abs(c[tag]-expected*m)<1e-14
print(c)
read.update(detuning_Hz=.25,electronics=dict(arms=[dict(bandwidth_Hz=b,responsivity_A_W=r)
            for b,r in ((.2,.5),(.4,.8))],mixer=dict(reference_Hz=.1,phase_rad=.2)))
request["limits"] = [dict(rule,channel=k,component=j) for k in
                     ("end_IQ_A","integrated_IQ_C","demodulated_XY_A") for j in (0,1)]
out = assess(signal(1),**request)
for a,b in product([1,1j,-1,-1j],repeat=2):
    gate, = detect(signal(1+.1*a+.2*b),**read)["gates"]
    for c in out["checks"]:
        t = c["test"]
        assert c["bounds"][0]<=gate[t["channel"]][t["component"]]<=c["bounds"][1]
assert assess(dict(status="failed_step"),**request)["status"]=="unresolved"
