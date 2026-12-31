"""Independent manual embedding with a scalar film, pattern and two incident faces."""
import numpy as np
from os_photonics.sheet_heat import stack,windows
from os_photonics.utilities import guide

args = guide("sheet_heat")["example"]
args["back"] = dict(args["front"],field_unit_v_m=.3)
args["sheets"][0]["admittance_S"] = [.003,.001]
out = windows(**args,padding=[0,2],tolerance_W=0.)
assert out["status"]=="unresolved" and all(l["heat"] is None for l in out["fine"]["layers"])
base = stack(**args)
def embed(row):
    a = np.zeros((5,7,2))
    a[2:3,2:5] = row
    return a.tolist()
def padded(p):
    return dict(p,ex=embed(p["ex"]),ey=embed(p["ey"]))
manual = stack(**dict(args,front=padded(args["front"]),back=padded(args["back"]),
                      frame=dict(args["frame"],origin_nm=[-240,-200,0]),
                      sheets=[dict(s,admittance_S=embed(s["admittance_S"])) for s in args["sheets"]]))
expected = 0
for a,b in zip(base["layers"],manual["layers"]):
    expected += np.abs(np.array(a["pixel_absorbed_W"])-b["pixel_absorbed_W"][2][2:5]).sum()
print(out["coarse_W"],manual["absorbed_W"],expected)
assert expected>0 and np.isclose(expected,out["total_l1_W"],atol=0,rtol=1e-12)
assert out["fine"]["absorbed_W"]==manual["absorbed_W"]
assert out["fine"]["layers"][1]["frame"]==manual["layers"][1]["frame"]
