"""Compare a two-port receiver across a higher-mode cutoff with native drives."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from os_photonics import hybrid_band, hybrid_facet, hybrid_heat, port_receiver
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["right"] = p["left"]
p["layers"] = [dict(guide=dict(p["left"],core_nm=[390,210]),length_nm=400,
                    shape=[2,2,2],k_core=.01)]
args = dict(parameters=p,frequencies_Hz=["250e12","280e12"],min_overlap=.9,source="synthetic")
assert hybrid_band.solve(**args)["samples"][1]["status"]=="changed_subspace"
report = hybrid_band.solve(**args,retain=[1,1])
assert [len(s["native_ports"]) for s in report["samples"]]==[4,2]
waves = [[.01,0],[0,.003]]
request = dict(report=report,source="synthetic",channels=["left0","right0"],
               reference_planes_nm=[0,400],phase="exp(-iwt)",power_unit="W",
               lines=[dict(frequency_Hz=f,incident=waves) for f in args["frequencies_Hz"]])
reader = Path(__file__).resolve().parents[1]/"os_photonics/port_receiver.py"
data = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),"--heat-fraction",".7"],
                                          input=json.dumps(request),text=True))
mapped = hybrid_heat.band(**request,index=0,heat_fraction=.7)
np.testing.assert_allclose(data["covered_sections"][0]["heat_W"],mapped["covered"]["heat_W"])
for row,line in zip(reversed(report["samples"]),data["receiver"]["lines"]):
    full = hybrid_facet.solve(**p,wavelength_nm=row["wavelength_nm"])["fine"]
    inputs = [[0,0]]*len(full["ports"])
    inputs[0],inputs[len(inputs)//2] = waves
    result = hybrid_facet.drive(full,inputs)
    watts = [abs(complex(*z))**2 for z in result["outgoing_sqrt_W"]]
    np.testing.assert_allclose(line["outgoing_power"],watts[::len(inputs)//2])
    np.testing.assert_allclose(line["absorbed_W"],result["absorbed_W"])
    extra = sum(line["other_guided_W"].values())
    assert abs(line["balance_W"])<1e-15 and abs(sum(watts)-sum(line["outgoing_power"])-extra)<1e-15
    print(len(inputs),line["outgoing_power"],extra,line["balance_W"])
assert extra>1e-7
weak = hybrid_band.solve(**dict(args,min_overlap=.9999),retain=[1,1])
assert port_receiver.solve(**dict(request,report=weak))["status"]=="partial"
square = guide("hybrid_band")["example"]
assert hybrid_band.solve(**square,retain=[1,1])["samples"][0]["status"]=="split_reference_block"
