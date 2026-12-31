"""Relabel a split pair, retain flux and heat, exclude ambiguous branches."""
import numpy as np
from unittest.mock import patch
from os_photonics import hybrid_band, hybrid_mechanics, port_receiver
from os_photonics.utilities import guide

# Two ends share the same spatial vectors. Never allow inter-end assignment.
v = np.eye(3)
t = np.array([[0,0,-1],[.6,.8,0],[-.8,.6,0]])
u,s,order,gap = hybrid_band._assign(list(v)+list(v),list(t)+list(v),[[1,2],[1,1,1]])
assert np.allclose(u.T @ np.vstack((t,v)),np.vstack((v,v)))
assert order[2]==0 and order[3:]==[3,4,5] and gap>1.99 and min(s)>.99

request = guide("hybrid_mechanics")["example"]
r = hybrid_mechanics.solve(**request)
real = hybrid_band.facet
def reordered(**kwargs):
    result = real(**kwargs)
    if kwargs["wavelength_nm"]<1550:
        return result
    f = result["fine"]
    q = np.eye(4)
    q[:2,:2] = turn
    traces = kwargs["_traces"]
    traces[:] = list(q.T @ traces)
    f["diagnostics"][0]["multiplicities"]=[1,1]
    f["ports"][0]["n_eff"]+=.0001  # synthetic splitting for a controlled crossing
    rotate = lambda a: hybrid_band._rotate(a,q)
    f["S"] = rotate(f["S"])
    f["absorption"] = list(map(rotate,f["absorption"]))
    f["radiation"] = {k:rotate(a) for k,a in f["radiation"].items()}
    for item in f["volumes"]:
        item["absorption"] = list(map(rotate,item["absorption"]))
        item["outside"] = rotate(item["outside"])
    return result

with patch.object(hybrid_band,"facet",reordered):
    turn = [[0,1],[-1,0]]
    assert hybrid_mechanics.solve(**request)["samples"][1]["status"]=="changed_subspace"
    request["band"]["assignment_gap"]=.1
    tracked = hybrid_mechanics.solve(**request)
    row = tracked["samples"][1]
    assert row["native_order"][:2]==[1,0] and row["ports"][1]==row["native_ports"][0]
    assert np.allclose(row["S"],r["samples"][1]["S"],rtol=0,atol=1e-12)
    args = dict(heat_fraction=.8,source="synthetic",channels=row["channels"],phase=r["phase"],
                reference_planes_nm=row["reference_planes_nm"],power_unit="W",
                lines=[dict(frequency_Hz="193e12",incident=[[.001,0],[0,.002],[0,.001],[0,0]])])
    def read(report):
        return port_receiver.heat(report=report,**args)
    assert np.allclose(read(r)["covered_sections"][0]["heat_W"],
                       read(tracked)["covered_sections"][0]["heat_W"],rtol=1e-12,atol=0)
    turn = np.array([[1,1],[-1,1]])/np.sqrt(2)
    tied = hybrid_mechanics.solve(**request)
    assert tied["samples"][1]["status"]=="ambiguous_assignment"
    assert read(tied)["grids"] is None
    print(row["assignment_margin"],tied["samples"][1]["assignment_margin"])
