"""Oblique plate, folded axes and balanced currents from a standalone table."""
from math import asin, cos, radians, sin, sqrt
from cmath import exp
from copy import deepcopy
import json
import subprocess
import sys
from os_photonics import process_lots, process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
ray = dict(wavelength_nm=400,angle_deg=45,polarization="s")
layer = dict(material_id="H",thickness_nm=125,bounds_nm=[90,160])
devices = [dict(id=q,unit="pair",axes=[0],stack=dict(substrate_n=1,layers=[layer]))
           for q in "RT"]
rows = [dict(id=q,quantity=q,device=q,limits_W=[0,.001],samples=[
    dict(ray,polarization=p,power_W=.0005) for p in "sp"]) for q in "RT"]
study["systems"] = [dict(id="pair",source="synthetic",stacks=devices,rows=rows,
                         layer_radius_nm=[1],resolution_nm=.25,export_table=True)]
table = process_lots.solve(**study)["systems"][0]["table"]

def arm(port,angles):
    return dict(port=port,responsivity_A_W=.5 if port=="+" else .35,power_W=.001,
                steps=[dict(channel=q,ray=ray,turn_deg=t) for q,t in zip("RTT",angles)])

paths = [arm("+",[0,30]),arm("-",[0,90])]
pair = dict(id="bridge",limits_A=[-.001,.001],paths=paths)
triple = dict(pair,id="unknown_phase",paths=[arm("+",[0,30,60])])
payload = json.dumps(dict(table=table,rows=[pair,triple]))
out = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                                         input=payload,text=True))
print(out)
assert out["acceptance"]=="pass"
lo,hi = out["channels"][0]["predicted_A"]
u,v = out["channels"][1]["predicted_A"]
c = cos(radians(30))
s = sin(radians(30))
a,b = radians(45),asin(sin(radians(45))/2)
for i in range(101):
    def airy(y,z):
        r = (y-z)/(y+z)
        return 1/(1+4*r*r*sin(4*3.141592653589793*(124+i/50)*cos(b)/400)**2/(1-r*r)**2)
    ts,tp = airy(cos(a),2*cos(b)),airy(1/cos(a),2/cos(b))
    assert lo<=.001*(1-ts)*(.5*(.75*ts+.25*tp)-.35*tp)<=hi
    for j in range(21):
        x,y = c*sqrt(ts),s*sqrt(tp)*exp(.3j*j)
        assert u<=.0005*(1-ts)*(ts*abs(s*x+c*y)**2+tp*abs(c*x-s*y)**2)<=v
assert hi-lo<1e-5
assert process_table.read(table=table,rows=[dict(pair,limits_A=[hi+.00001,.001])])["acceptance"]=="fail"
gap = deepcopy(pair)
gap["paths"][1]["steps"][-1]["ray"] = dict(ray,angle_deg=22)
g = process_table.read(table=table,rows=[gap])["channels"][0]
assert g["unmatched_indices"]==[1] and g["uncovered_A"]==.00035
assert g["predicted_A"][0]<lo and g["predicted_A"][1]>hi

cal = deepcopy(pair)
cal["ports"] = {}
cal["contrast_limits"] = [0,.2]
for path in cal["paths"]:
    nominal = path.pop("responsivity_A_W")
    cal["ports"][path["port"]] = dict(source="synthetic",dark_A=[1e-6,2e-6],linear_max_A=.0002,
        samples=[dict(wavelength_nm=400,responsivity_A_W=[nominal-.01,nominal+.01])])
def check():
    return process_table.read(table=table,rows=[cal])
result = check()
print(result)
assert result["acceptance"]=="pass"
ch = result["channels"][0]
for i in range(101):
    ts,tp = airy(cos(a),2*cos(b)),airy(1/cos(a),2/cos(b))
    for gain in (.49,.51):
        for other in (.34,.36):
            for dark in (1e-6,2e-6):
                for offset in (1e-6,2e-6):
                    pos = .001*(1-ts)*gain*(.75*ts+.25*tp)+dark
                    neg = .001*(1-ts)*other*tp+offset
                    assert ch["predicted_A"][0]<=pos-neg<=ch["predicted_A"][1]
                    assert ch["contrast"][0]<=(pos-neg)/(pos+neg)<=ch["contrast"][1]
cal["ports"]["+"]["linear_max_A"] = 5e-5
assert check()["acceptance"]=="fail"
cal["ports"]["+"]["linear_max_A"] = .0002
cal["contrast_limits"] = [-1,0]
assert check()["acceptance"]=="fail"
for port in cal["ports"].values():
    port["dark_A"] = [0,0]
for path in cal["paths"]:
    path["power_W"] = 0
assert check()["acceptance"]=="unresolved" and check()["channels"][0]["contrast_undefined_possible"]
