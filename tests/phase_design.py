"""Reconstruct a synthetic recipe from independent recursive delay and power."""
import cmath
import math
from os_photonics import phase_design, solve
from os_photonics.utilities import guide

job = guide("phase_design")["example"]
assert phase_design.solve(**job)["ticks"] == [60]
job["targets"][0]["targets"]={"r.phase_rad":[0,.1]}
job["targets"]=job["targets"][:1]
assert phase_design.solve(**job)["fabricated"]["status"]=="undefined_phase"

stack=dict(substrate_n=1.52,layers=[dict(n=[2.1,.01],thickness_nm=74),
                                  dict(n=1.4,thickness_nm=103)])
nodes=[]
for w,pol,angle,error in [(510,"s",12,0),(630,"p",31,0),(540,"p",20,1),(570,"s",25,-1)]:
    node=dict(wavelength_nm=w,polarization=pol,angle_deg=angle)
    layers=[dict(layer,thickness_nm=d+error) for layer,d in zip(stack["layers"],[80,96])]
    case=dict(node,substrate_n=1.52,layers=layers)
    delay,film=[o["result"] for o in solve([dict(case,task="delay",method="local"),
                                           dict(case,task="film")])]
    goals={"R":[film["R"],.005],"T":[film["T"],.005]}
    for p in "rt":
        goals[p+".phase_rad"]=[cmath.phase(complex(*delay["samples"][0][p]))+math.tau,.02]
        for k in ("gd_fs","gdd_fs2"):
            goals[p+"."+k]=[delay[p][k],.02]
    nodes.append(dict(node,offset_nm=[error,error],targets=goals))
job=dict(source="synthetic",stack=stack,targets=nodes[:-1],holdout=nodes[-1:],
         bounds_nm=[[60,90],[85,115]],tick_nm=1)
r=phase_design.solve(**job)
print(r["initial"]["score"], r["fabricated"]["score"], r["ticks"], r["holdout"]["score"])
assert r["ticks"]==[80,96] and r["holdout"]["score"]<1e-20
assert r["fabricated"]["status"]=="pass" and r["initial"]["status"]=="fail"
nodes[-1]["targets"]["R"]=[1,.01]
challenge=phase_design.solve(**job)
assert challenge["stack"]==r["stack"] and challenge["holdout"]["status"]=="fail"
assert challenge["status"]=="fail" and r["status"]=="pass"
