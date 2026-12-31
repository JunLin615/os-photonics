"""Change coordinates, phase, point order and face order without changing the physical S."""
import json
from pathlib import Path
import runpy
import subprocess
import sys
from copy import deepcopy
import numpy as np
from os_photonics import port_metric

sample = runpy.run_path(str(Path(__file__).with_name("port_flux.py")))
request,s,row,pairs,a = (sample[k] for k in ("request","s","row","pairs","a"))
for face in row["faces"]:
    face["uv_m"] = [[1e-6,2e-6],[2e-6,1e-6]]
def complex_values(x):
    p = np.asarray(x)
    return p[...,0]+1j*p[...,1]

def change(frequency,ix,ox):
    r = deepcopy(row)
    r.update(frequency_Hz=frequency,S=pairs(np.linalg.solve(ox,s@ix)))
    for face,ids in zip(r["faces"],[[1,0],[2]]):
        for name in ("area_m2","uv_m"):
            face[name].reverse()
        for direction,m in (("incident",ix),("outgoing",ox)):
            f = complex_values(face[direction])[:,::-1]
            face[direction] = pairs(np.einsum("ij,ipq->jpq",m[np.ix_(ids,ids)],f))
    r["faces"].reverse()
    return r

ix = np.array([[0,1j,0],[1,.4,0],[0,0,-2j]])
ox = np.array([[1,.7j,0],[.2j,1,0],[0,0,1j]])
mid = change("194e12",ix,ox)
end = change("195e12",ox,ix)
args = dict(request,samples=[end,row,mid],impedance_ohm=300,min_overlap=.99,max_relative_error=1e-10)
report = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.port_metric","--track"],
                    text=True,input=json.dumps(args)))
assert report["solved"]==3
for item in report["samples"][1:]:
    np.testing.assert_allclose(item["S"],report["samples"][0]["S"],atol=1e-13)
print(report["samples"][1]["registration"])
result = port_metric.apply(report=report,lines=[dict(frequency_Hz="194e12",incident=pairs(np.linalg.solve(ix,a)))])
np.testing.assert_allclose(complex_values(result["lines"][0]["native_outgoing"]),np.linalg.solve(ox,s@a),atol=1e-9)
# Replace right mode with an orthogonal polarization at the same positive flux.
bad = deepcopy(mid)
for direction in ("incident","outgoing"):
    ex,ey,hx,hy = complex_values(bad["faces"][0][direction])[0].T
    bad["faces"][0][direction] = pairs(np.array([[-ey,ex,-hy,hx]]).transpose(0,2,1))
partial = port_metric.track(**dict(args,samples=[row,bad,end]))
assert [r["status"] for r in partial["samples"]]==["solved","tracking_mismatch","tracking_gap"]
assert all(r["S"] is None for r in partial["samples"][1:])
bad["faces"][0]["uv_m"][0][0] += 1e-9
with np.testing.assert_raises_regex(ValueError,"coordinates"):
    port_metric.track(**dict(args,samples=[row,bad]))
