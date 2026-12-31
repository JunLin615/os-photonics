"""Unitary rephasings and point permutations with nonzero cross flux."""
from copy import deepcopy
from pathlib import Path
import runpy
import json
import numpy as np
from os_photonics import port_metric as pm

base = runpy.run_path(str(Path(__file__).with_name("port_flux.py")))
row,pairs,s,a,request = [base[k] for k in ("bad","pairs","s","a","signed_request")]
for face in row["faces"]:
    face["uv_m"] = [[0,0],[1e-6,0]]
def unpack(x):
    p = np.asarray(x)
    return p[...,0]+1j*p[...,1]

def changed(f):
    r = deepcopy(row)
    r["frequency_Hz"] = str(f)
    u = np.array([[1,1j,0],[1j,1,0],[0,0,-1j*np.sqrt(2)]])/np.sqrt(2)
    v = np.diag([1j,-1,1])
    r["S"] = pairs(v.conj().T@s@u)
    for face,ids in zip(r["faces"],[[1,0],[2]]):
        for name in ("area_m2","uv_m"):
            face[name].reverse()
        for name,m in (("incident",u),("outgoing",v)):
            traces = unpack(face[name])[:,::-1]
            face[name] = pairs(np.einsum("ij,ipq->jpq",m[np.ix_(ids,ids)],traces))
    r["faces"].reverse()
    return r,u.conj().T@a

mid,drive = changed("195e12")
anchor = dict(source="synthetic external",faces=row["faces"],frequency_Hz=mid["frequency_Hz"])
args = dict(request,signed_flux=True,impedance_ohm=300,min_overlap=.99,max_relative_error=1e-10)
report = pm.track(**dict(args,samples=[mid,row]))
assert report["solved"]==2
first,last = report["samples"]
anchored = pm.track(**dict(args,samples=[mid],anchor=anchor))
assert anchored["anchor_source"]==anchor["source"]
np.testing.assert_allclose(anchored["samples"][0]["S"],first["S"],atol=1e-13)
null = deepcopy(anchor)
null["faces"][1]["outgoing"] = np.zeros((1,2,4,2)).tolist()
with np.testing.assert_raises(ValueError):
    pm.track(**dict(args,samples=[mid],anchor=null))
np.testing.assert_allclose(last["S"],first["S"],atol=1e-13)
state = json.loads(json.dumps(pm.checkpoint(pm.track(**dict(args,samples=[row])))))
again = pm.track(**dict(args,samples=[mid],resume=state))
np.testing.assert_allclose(again["samples"][0]["S"],last["S"],atol=1e-13)
out = pm.apply(report=report,lines=[dict(frequency_Hz=mid["frequency_Hz"],incident=pairs(drive))])
net = sum(out["output_power"])-out["incident_power"]
np.testing.assert_allclose(net,base["net"],rtol=1e-12)
print(net,max(x["relative_error"] for x in last["registration"]))
for name in ("incident","outgoing"):
    ex,ey,hx,hy = unpack(mid["faces"][0][name])[0].T
    mid["faces"][0][name] = pairs(np.array([[-ey,ex,-hy,hx]]).transpose(0,2,1))
bad = pm.track(**dict(args,samples=[row,mid,dict(row,frequency_Hz="196e12")]))
assert [r["status"] for r in bad["samples"]]==["solved","tracking_mismatch","tracking_gap"]
