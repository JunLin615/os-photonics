"""Mirror z, subdivide a tilted dielectric and compare volume loss with flux."""
from copy import deepcopy
import numpy as np
from os_photonics import hybrid_mechanics,port_receiver
from os_photonics.utilities import guide
p = guide("hybrid_mechanics")["example"]
p["band"]["frequencies_Hz"] = ["194e12"]
layer = p["band"]["parameters"]["layers"][0]
layer["guide"] = dict(layer["guide"],center_nm=[25,15])
layer.update(nodes=10,padding=[1,1],k_clad=.001)
section = p["sections"][0]
section["face_m"][2][1] = 0
def run(x):
    strain = section["photoelastic"]["strain"]
    strain[0][2] = strain[2][0] = x
    strain[1][2] = strain[2][1] = -x/2
    r = hybrid_mechanics.solve(**p)
    row = r["samples"][0]
    assert row["status"]=="solved",row.get("reason")
    data = port_receiver.heat(report=r,heat_fraction=1,channels=row["channels"],
           reference_planes_nm=row["reference_planes_nm"],source="synthetic",phase=r["phase"],power_unit="W",
           lines=[dict(frequency_Hz="194e12",incident=[[.003,0],[0,.002],[.001,0],[.001,.001]])])
    line = data["receiver"]["lines"][0]
    delta = sum(abs(t["quadrature_delta_W"]) for t in data["covered_sections"])
    print(x,line["absorbed_W"],delta)
    assert abs(line["balance_W"])<1e-15 and delta<1e-15
    s = np.array([[complex(*z) for z in a] for a in row["S"]])
    assert np.max(abs(s-s.T))<1e-10
    return s
a = run(.003)
b = run(-.003)
assert np.max(abs(a-b))>1e-5
assert np.max(abs(a-np.roll(b,(2,2),axis=(0,1))))<1e-10
layer["length_nm"] = 250
p["band"]["parameters"]["layers"].append(deepcopy(layer))
p["sections"].append(section)
assert np.max(abs(a-run(.003)))<1e-10
