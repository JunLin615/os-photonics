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
