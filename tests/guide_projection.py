"""Reference-plane guided subspaces across variable multiplicity and cutoff."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from os_photonics import hybrid_band, hybrid_facet, hybrid_heat
from os_photonics.utilities import guide

# Synthetic trace algebra. Two modes become three, then one. A gauge
# change within the enlarged degenerate space must leave traces unchanged.
a = np.eye(3)[:2]
turn = np.array([[.6,.8,0],[-.8,.6,0],[0,0,1.]])
waves = dict(left=[[.6,.8],[-.8,.6]],right=[])
u,s = hybrid_band._project_waves(a,turn,[[2],[]],[[3],[]],waves,False)
np.testing.assert_allclose(u.T @ turn,waves["left"] @ a,atol=1e-14)
assert min(s)>.999999
assert hybrid_band._project_waves(a,a[:1],[[2],[]],[[1],[]],waves,False)=="insufficient_guided_rank"

args = guide("hybrid_band")["example"]
p = args["parameters"]
p["layers"] = [dict(guide=dict(p["left"],core_nm=[200,250]),length_nm=400,shape=[2,2,2],k_core=.01)]
waves = dict(left=[[.6,.8]],right=[[-.8,.6]])
def check(args,waves,counts):
    report = hybrid_band.solve(**args,project_waves=waves)
    assert report["status"]=="solved",[r["status"] for r in report["samples"]]
    assert [len(s["native_ports"]) for s in report["samples"]]==counts
    incident = [[.01,0],[0,.003]]
    request = dict(report=report,source="synthetic",channels=["left0","right0"],
                   reference_planes_nm=[0,400],phase="exp(-iwt)",power_unit="W",
                   lines=[dict(frequency_Hz=f,incident=incident) for f in args["frequencies_Hz"]])
    reader = Path(__file__).resolve().parents[1]/"os_photonics/port_receiver.py"
    data = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),"--heat-fraction",".7"],
                                              input=json.dumps(request),text=True))
    mapped = hybrid_heat.band(**request,index=0,heat_fraction=.7)
    np.testing.assert_allclose(data["covered_sections"][0]["heat_W"],mapped["covered"]["heat_W"])
    for row,line in zip(report["samples"],data["receiver"]["lines"]):
        full = hybrid_facet.solve(**args["parameters"],wavelength_nm=row["wavelength_nm"])["fine"]
        t = np.array(row["local_from_reference"])
        np.testing.assert_allclose(t.T @ t,np.eye(2),atol=1e-13)
        result = hybrid_facet.drive(full,(t @ incident).tolist())
        outgoing = np.array([complex(*z) for z in result["outgoing_sqrt_W"]])
        selected = t.T @ outgoing
        np.testing.assert_allclose(line["outgoing_power"],abs(selected)**2,atol=1e-18)
        np.testing.assert_allclose(line["absorbed_W"],result["absorbed_W"])
        extra = sum(line["other_guided_W"].values())
        assert abs(line["balance_W"])<1e-15 and abs(np.linalg.norm(outgoing-t @ selected)**2-extra)<1e-15
        print(len(outgoing),row["min_cosines"],extra,line["balance_W"])
    return report
r = check(args,waves,[4,4])
assert any(abs(complex(*z))>.01 for item in r["samples"][0]["other_guided"] for z in item["S"])
with np.testing.assert_raises_regex(ValueError,"orthonormal"):
    hybrid_band.solve(**args,project_waves=dict(waves,left=[[.5,.5]]))

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["right"] = p["left"]
p["layers"] = [dict(guide=dict(p["left"],core_nm=[390,210]),length_nm=400,shape=[2,2,2],k_core=.01)]
args = dict(parameters=p,frequencies_Hz=["280e12","250e12"],min_overlap=.9,source="synthetic")
check(args,dict(left=[[1,0]],right=[[1,0]]),[4,2])
assert hybrid_band.solve(**args,project_waves=waves)["samples"][1]["status"]=="weak_overlap"
too_many = dict(left=[[1,0],[0,1]],right=[])
assert hybrid_band.solve(**args,project_waves=too_many)["samples"][1]["status"]=="insufficient_guided_rank"
