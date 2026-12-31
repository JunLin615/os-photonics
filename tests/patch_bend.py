"""Synthetic plate and finite thermal footprint against independent balances."""
import json
import numpy as np
from numpy.testing import assert_allclose as close
from os_photonics import patch_bend as bend

args = bend.example()
# Equal-modulus, equal-thickness free bilayer. Exact midplane strain and curvature.
law = args["laws"][0]
h = 80e-9
for dt in (-4.,4.):
    plate = bend.laminate([law,law],[300.,300.+dt],[h,h],[-h/2,h/2],[1.,1.],0.)
    close(plate["strain"],dt*1e-4/2)
    close(plate["curvature_per_m"],3*dt*1e-4/(4*h))

cold = json.dumps(args)
s = bend.solve(**args)
assert s["status"]=="converged" and len(s["history"])>=2
assert cold==json.dumps(args)
json.dumps(s,allow_nan=False)
m,o,l = s["mechanics"],s["optical"],s["ledger"]
print("k, force, hot thickness",m["curvature_per_m"],m["force_N_m"],m["hot_thickness_m"])
# Integrate stress by two-point Gauss over each real component.
force = m["strain"]*1e4
moment = 0.
for i,(law,T) in enumerate(zip(args["laws"]+args["support_laws"],s["used_K"])):
    h = m["thickness_m"][i]
    f = [32*32/32000,25*32/32000,1,1][i]
    for side in (-1,1):
        z = m["centers_m"][i]+side*h/(2*np.sqrt(3))
        sigma = law["E_Pa"]/(1-law["nu"])*(m["strain"]+m["curvature_per_m"]*z-
                                          law["alpha_per_K"]*(T-300))
        force += sigma*h*f/2
        moment += z*sigma*h*f/2
close([force,moment],[0.,0.],atol=1e-17)
assert abs(moment)<1e-24 and all(x<0 for x in m["force_N_m"][:2])
# Verify actual second plane and stripe z coordinates sent to Maxwell.
for line in o["lines"]:
    a,b,c = [complex(*r["epsilon_r"]) for r in line["support"]]
    close((b-c)/(a-c),m["hot_thickness_m"][2]/40e-9-1,rtol=1e-7)
for box,i in zip(o["boxes"],s["box_owner"]):
    if i<2:
        assert box["high_nm"][2] in m["relief_z_nm"]
        close(box["high_nm"][2]-box["low_nm"][2],1e9*m["hot_thickness_m"][i],rtol=1e-13)
assert l["stripe_W"]>l["relief_W"]>0
net = sum(r["fine"]["source_W"]-r["fine"]["states"]["total"]["vacuum_W"] for r in o["results"])
T = np.array(s["thermal"]["temperature_K"]).reshape(9,4,5)
bath = (T[-1]-300).sum()*2*(40e-9)**2/45e-9
close(bath,l["mapped_support_W"]+l["stripe_W"]+l["relief_W"],rtol=1e-8)
close(bath+l["unassigned_W"],net,rtol=1e-7)
print("bath, missing, optical mismatch W",bath,l["unassigned_W"],l["balance_W"])
assert bend.solve(**args,max_omitted_W=1e-9)["status"]=="outside_window_budget"
bad = bend.solve(**dict(args,case=dict(args["case"],nodes=12)))
assert bad["status"]=="unresolved_optical" and "thermal" not in bad
print("12 to 24", [r["max_change"] for r in bad["optical"]["results"]])
