"""Independent Fresnel recursion across a flipped plate and a finite slit."""
from cmath import exp
import json
from math import pi, sqrt, isclose
import subprocess
import sys
from os_photonics import film_map

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
out = json.loads(subprocess.check_output(cmd,input=subprocess.check_output(cmd+["--example","mapped_batch"])))["results"]
plan = out["design"]["best"]
audit = out["audit"]
assert set(audit["predictions"])=={"linear","radial"}
assert audit["training"]["sharp"]["reference"]["status"]=="fail"
assert audit["training"]["flat"]["gauge"]["status"]=="fail"


def reflect(w,x,y,r):
    a = 1+.002*x+.001*y+r*(x*x+y*y)
    b = a-.004*x
    q = [sqrt(n*n-.5) for n in (1,1.8,sqrt(1.5),1.5,sqrt(1.5),1)]
    amp = 0j
    for j,d in reversed(list(enumerate([0,61.08*a,60.6*a,500,60.18*b]))):
        f = (q[j]-q[j+1])/(q[j]+q[j+1])
        amp = (f+amp)/(1+f*amp)*exp(4j*pi*q[j]*d/w)
    return abs(amp)**2


for key,pred in audit["predictions"].items():
    r = .0002 if key=="radial" else 0
    assert pred["training_resolved"] and not pred["bounds_violations"]
    assert isclose(pred["thickness_nm"]["part"]["edge"][2],60.18*(.975+250*r))

    def R(w):
        return .75*reflect(w,15,5,r)+.25*reflect(w,5,0,r)

    def slit(w):
        return (R(w-20)+2*R(w)+R(w+20))/4

    for label,value in zip(("leak","signal","ammeter"),(slit(532),1-slit(600),.0005*(1-R(600)))):
        row = pred["blind"][label]
        lo,hi = row["prediction"]
        assert lo<=value<=hi
        assert row["status"]==("pass" if key=="linear" else "fail")
        print(key,label,value,lo,hi)
    assert pred["blind"]["ammeter"]["design_status"]=="pass"

args = film_map.example()
args["observations"][-1]["limits"] = [0,0]
result = film_map.solve(plan=plan,**args)
assert result["training"]==audit["training"] and result["predictions"].keys()==audit["predictions"].keys()
assert result["predictions"]["linear"]["blind"]["ammeter"]["status"]=="fail"
for field,value in [("role","witness"),("spot",{"edge":.5})]:
    args = film_map.example()
    args["observations"][-2][field] = value
    try:
        film_map.solve(plan=plan,**args)
    except ValueError:
        continue
    raise AssertionError(field)

beam = json.loads(subprocess.check_output(cmd,input=subprocess.check_output(cmd+["--example","mapped_beam"])))["results"]["beam"]
assert set(beam["predictions"])=={"linear","radial"}
for key,row in beam["predictions"].items():
    for name,sensor in row.items():
        assert sensor["unmapped_W"]==.0001
        bins = sensor["bins"]
        assert bins["rim"]["current_A"]==[0,.00005]
        assert sensor["prediction"][1]-sensor["prediction"][0]>=.00005
        print(key,name,sensor["status"],sensor["prediction"])
    assert row["signal"]["status"]=="unresolved"
