"""Check coherent converter sequences and unknown-phase power observations."""
from copy import deepcopy
import json
import subprocess
import sys

import numpy as np
from os_photonics import process_lots, process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
ray = dict(wavelength_nm=600,angle_deg=0,polarization="p")
row = dict(id="T",device="part",quantity="T",limits_W=[0,.001],samples=[
    dict(ray,polarization=p,power_W=.0005) for p in "sp"])
study["systems"] = [dict(id="filter",source="synthetic filter",resolution_nm=.25,
    export_table=True, layer_radius_nm=[1],stacks=[dict(id="part",unit="part",
    stack=study["job"]["stacks"][0]["stack"],axes=[0])],rows=[row])]
base = process_lots.solve(**study)["systems"][0]["table"]
plate = np.array([[.6,.8j],[.8j,.6]])
analyzer = np.array([[.5,.5j],[0,0]])

def device(name,matrix):
    sample = dict(wavelength_nm=600,angle_deg=0,
                  matrix=[[[z.real,z.imag] for z in line] for line in matrix])
    return dict(id=name,kind="synthetic",source="analytic fixture",quantity="T",
                side="front",planes="physical faces",samples=[sample])

def step(name,angle=0):
    return dict(channel=name,ray=ray,turn_deg=angle)

def reader(**request):
    return json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                      input=json.dumps(request),text=True))

converters = [device("P",plate),device("A",analyzer)]
table = reader(table=base,converters=converters)
steps = [step("P"),step("A",30)]
arm = dict(id="power",limits_W=[0,.001],paths=[dict(steps=steps,power_W=.001)])
current = dict(id="meter",limits_A=[0,.001],paths=[dict(steps=steps+[step("T")],
               power_W=.001,responsivity_A_W=.7,port="+")])
mixed = dict(id="phase",limits_W=[0,.001],paths=[dict(
    steps=[step("P"),step("T"),step("A",30)],power_W=.001)])
out = reader(table=table,rows=[row,arm,current,mixed])
print(out)
assert out["acceptance"]=="pass"
film,exact,diode,unknown = out["channels"]
rot = np.array([[np.sqrt(3),1],[-1,np.sqrt(3)]])/2
value = .001*np.linalg.norm(analyzer@rot@plate[:,1])**2
np.testing.assert_allclose(exact["predicted_W"],value,atol=1e-18,rtol=0)
np.testing.assert_allclose(diode["predicted_A"],.7*value/.001*np.array(film["predicted_W"]))
a,b = unknown["predicted_W"]
for phase in np.linspace(0,2*np.pi,201):
    for flux in film["predicted_W"]:
        power = flux*np.linalg.norm(analyzer@rot@np.diag([1,np.exp(1j*phase)])@plate[:,1])**2
        assert a-1e-18<=power<=b+1e-18
assert b-a>1e-4
assert reader(table=table,rows=[row,dict(arm,limits_W=[value*1.2,.001])])["acceptance"]=="fail"
missing = deepcopy(arm)
missing["paths"][0]["steps"][0]["ray"] = dict(ray,angle_deg=10)
assert reader(table=table,rows=[missing])["channels"][0]["unmatched_indices"]==[0]
for bad in [dict(converters[0],source=""),device("active",1.1*plate),device("T",plate)]:
    try:
        process_table.attach(table=base,converters=[bad])
    except ValueError:
        continue
    raise AssertionError(bad)

# A vendor reports intensity only. The same shared film control, measured
# power bounds and phase-sensitive route must pass simultaneously.
vendor = dict(id="V",device="vendor",kind="synthetic",source="catalogue bounds",
              side="rear",quantity="R",samples=[dict(ray,polarization=p,fraction=f)
              for p,f in zip("sp",[[.25,.36],[.81,.9]])])
joint = reader(table=base,converters=converters,observations=[vendor])
monitor = dict(id="V",device="vendor",quantity="R",limits_W=[.0008,.00091],
               samples=[dict(ray,power_W=.001)])
route = dict(id="mixed",limits_W=[0,.001],paths=[dict(power_W=.001,
             steps=[step("T"),step("P"),step("V"),step("A",30)])])
out = reader(table=joint,rows=[row,monitor,route])
assert out["acceptance"]=="pass"
a,b = out["channels"][-1]["predicted_W"]
print(a,b)
for phase in np.linspace(0,2*np.pi,201):
    for flux in film["predicted_W"]:
        for s in (.25,.36):
            for p in (.81,.9):
                mirror = np.diag([np.sqrt(s),np.sqrt(p)*np.exp(1j*phase)])
                power = flux*np.linalg.norm(analyzer@rot@mirror@plate[:,1])**2
                assert a-1e-18<=power<=b+1e-18
assert reader(table=joint,rows=[row,monitor,dict(route,limits_W=[a,b/2])])["acceptance"]=="unresolved"
assert reader(table=joint,rows=[row,dict(monitor,limits_W=[0,.0007]),route])["acceptance"]=="fail"
partial = reader(table=base,converters=converters,observations=[dict(vendor,samples=vendor["samples"][1:])])
assert reader(table=partial,rows=[route])["channels"][0]["uncovered_W"]==.001

# Two circular states with equal s,p powers route into opposite ports.
B = np.array([[.5,-.5j],[.5,-.5j]])
C = B.conjugate()
def pair(r,t):
    return [dict(device(q,M),device="splitter",quantity=q[0]) for q,M in zip(("RR","TT"),(r,t))]
split = reader(table=base,converters=pair(B,C))
for sign in (-1,1):
    launch = [[2**-.5,0],[0,sign*2**-.5]]
    arms = [dict(jones=launch,power_W=.001,port=port,responsivity_A_W=.5,
                 steps=[dict(channel=q,ray=dict(ray,polarization="jones"),turn_deg=23)])
            for port,q in zip("+-",("RR","TT"))]
    difference = dict(id="split",limits_A=[-.001,.001],paths=arms)
    prediction = reader(table=split,rows=[difference])["channels"][0]["predicted_A"]
    np.testing.assert_allclose(prediction,sign*.0005,atol=1e-18,rtol=0)
for bad in [pair(B,B),pair(B,C)[:1]]:
    try:
        process_table.attach(table=base,converters=bad)
    except ValueError:
        continue
    raise AssertionError("invalid joint ports")

# Sided pairs pass alone at either sign. Only opposing reflection signs
# conserve power under simultaneous drive.
def bilateral(sign,error=0):
    result = []
    for name,gain in zip(("RF","TF","RB","TB"),(.6,.6,sign*.6,.6)):
        channel = dict(device(name,gain*np.eye(2)),side=name[1],quantity=name[0],device="shared")
        channel["samples"][0]["error_norm"] = error
        result.append(channel)
    return result

for bad in (bilateral(1),bilateral(-1,.09),bilateral(-1,-.01)):
    try:
        process_table.attach(table=base,converters=bad)
    except ValueError:
        continue
    raise AssertionError("unsupported joint gain or error")
channels = bilateral(-1,.02)
both = reader(table=base,converters=channels)
vec = [[2**-.5,0],[0,0]]
def launch(name):
    return dict(jones=vec,counter_jones=vec,power_W=.001,
                steps=[dict(channel=name,ray=dict(ray,polarization="jones"))])
power = dict(id="sum",limits_W=[.0007,.00075],paths=[launch("RF")])
null = dict(id="null",limits_A=[0,.000001],paths=[dict(launch("TF"),port="+",responsivity_A_W=.5)])
result = reader(table=both,rows=[power,null])
print(result)
assert result["acceptance"]=="unresolved"
np.testing.assert_allclose(result["channels"][0]["predicted_W"],.002*np.square([.58,.62]))
np.testing.assert_allclose(result["channels"][1]["predicted_A"],[0,4e-7])
# Independent complex-field perturbations of all four blocks.
rng = np.random.default_rng(32)
for _ in range(100):
    err = rng.normal(size=(4,2,2))+1j*rng.normal(size=(4,2,2))
    r,t,u,v = err*(.02/np.linalg.norm(err,ord=2,axis=(1,2)))[:,None,None]
    eye = .6*np.eye(2)
    S = np.block([[eye+r,eye+v],[eye+t,-eye+u]])
    assert np.linalg.norm(S,2)<=1
    out = S@np.array([1,0,1,0])/np.sqrt(2)
    for x,(k,unit,gain) in zip(result["channels"],[(0,"W",.001),(2,"A",.0005)]):
        lo,hi = x["predicted_"+unit]
        assert lo<=gain*np.linalg.norm(out[k:k+2])**2<=hi

# Crossed calibration intervals and conditional prediction spans.
cal = dict(id="cal",source="synthetic alignment",valid_s=[-1,5])
timed = reader(table=base,converters=[dict(c,calibration=cal) for c in channels])
diode = dict(source="synthetic",calibration=dict(cal,id="amp",valid_s=[2,9]),
             dark_A=[0,1e-6],linear_max_A=.001,
             samples=[dict(wavelength_nm=600,responsivity_A_W=[.4,.6])])
meter = dict(id="range",limits_A=[.00035,.00037],ports={"+":diode,"-":diode},
             paths=[dict(launch("RF"),port="+")])
for t in (2,5):
    query = dict(meter,time_s=t)
    report = reader(table=timed,rows=[query],calibration_budget=True)
    assert report["acceptance"]=="unresolved"
    budget = report["channels"][0]["calibration_budget"]
    print(budget)
    for name,span in (("both_fixed",[360,360]),("nominal_jones",[287,433]),
                      ("centered_ports",[336.4,384.4])):
        np.testing.assert_allclose(budget[name]["predicted_A"],np.array(span)*1e-6)
for invalid in (meter,dict(meter,time_s=0),dict(meter,time_s=6)):
    try:
        process_table.read(table=timed,rows=[invalid])
    except ValueError:
        continue
    raise AssertionError("invalid calibration window")
