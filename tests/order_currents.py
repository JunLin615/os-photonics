"""Uniform glass translated in x leaves the analytic transverse return unchanged."""
from pathlib import Path
from runpy import run_path
import json
from os_photonics import order_process as process

case = run_path(str(Path(__file__).with_name("order_band.py")))
receiver = dict(axis=[0,0,1],half_angle_deg=5,
                lines=[dict(wavelength_nm=600,angle_deg=0,power_W=.001,jones=[[0,0],[1,0]])])
power = dict(source="glass Fresnel",kind="analytic",scenario="nominal",receiver=receiver,
             observed_W=.001*.96,tolerance_W=1e-10)
report = process.continuous(model=case["model"],designs=dict(glass=case["geometry"]),
                            axes=dict(move=[dict(dx_nm=30)]),steps=1,max_cases=3,
                            envelopes=dict(glass=[dict(slope_W=dict(move=0),error_W=1e-12,source="translation")]),
                            min_width_nm=10,min_depth_nm=20,holdouts=[power],
                            requirements=[dict(receiver=receiver,lower_W=.0009,upper_W=.001)])
sensor = case["inputs"]()
sensor["lines"].pop()
p,m = case["reference"](600,.5,2)+[1e-20,2e-20]
required = dict(difference_A=[float(p-m)-1e-22,float(p-m)+1e-22])
archive = process.arrays(report,detector=sensor,grid=case["grid"],required=required,holdouts=[],
                         quadrature=dict(R=case["quadrature"],T=case["quadrature"]))
batch = dict(positive=sensor["positive"],negative=sensor["negative"],
             calibrations=[sensor["lines"][0]["calibration"]])
csv = ("batch,design,scenario,reading,observed_A,tolerance_A,kind,source\n"+
       "".join(f"lot,glass,{key},difference_A,{p-m},1e-25,independent_numerical,K=0\n"
               for key in report["scenarios"]))
def model(slope):
    return dict(slope_A=dict(move=slope),error_A=1e-26,source="translation and assumed solve error")
maps = dict(difference_A=model(0),positive_A=model(0))
def read():
    out = process.currents(archive,batches=dict(lot=batch),holdouts_csv=csv,required=required,
                           envelopes=dict(lot=dict(glass=maps)))
    json.dumps(out,allow_nan=False)
    return out["results"]["lot"]["designs"]["glass"]
assert read()["status"]=="unresolved"
maps["negative_A"]=model(0)
d = read()
print(d["continuous"],d["contacts"])
assert d["status"]=="pass"
a,b=d["continuous"]["difference_A"]["covered_A"]
assert a<=p-m<=b
maps["difference_A"]=model(3e-22)
assert read()["status"]=="unresolved"
maps["difference_A"]=model(0)
maps["negative_A"]=model(3e-18)
assert read()["status"]=="unresolved"
required["difference_A"]=[2e-18,3e-18]
assert read()["status"]=="fail"
