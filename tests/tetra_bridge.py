"""Two equal shunts and a differential bridge, then driven two-cell restart."""
from math import isclose
from scipy.constants import epsilon_0
from os_photonics import tetra_bias as t

case = t.bridge_example()
d = case["device"]
mesh = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000]],
            tetrahedra=[[0,1,2,3]],regions=["a"],
            boundaries=dict(a=[[0,1,3]],b=[[0,2,3]],wall=[[1,2,3],[0,1,2]]))
d.update(mesh=mesh,fixed_C=[0],epsilon_r=[2],mobility_m2_Vs=[0],diffusivity_m2_s=[0])
for e in d["electrodes"].values():
    e.update(voltage_V=0,speed_m_s=0,reservoir_C_m3=0)
c,g = 2e-16,1e-7
cb,gb = 1e-16,1.5e-7
plate = 2*epsilon_0*.5e-12/.25e-6
case.update(previous_C=[0],thermal=dict(previous_K=[300]*4,carrier_J_C=1,
    shunt_cells=dict(a=0,b=0),branch_cells=[0],network=dict(conductivity_W_mK=[1],
    capacity_J_K=[1e-15],boundaries=dict(a={},b={},wall={}))))
drive = [(1e-9,.2),(3e-9,-.3),(2e-9,0)]
case["frames"] = [dict(dt_s=dt,source_V=dict(a=v,b=-v),
    lines=[dict(wavelength_nm=600,absorbed_W=[0],quantum_yield=[0])]) for dt,v in drive]
v = 0
T = 300
def close(x,y):
    assert isclose(x,y,rel_tol=1e-11,abs_tol=1e-30),(x,y)
for (dt,s),r in zip(drive,t.expose(**case)["history"]):
    # Antisymmetry pins the internal node to 0. Bridge voltage is twice v.
    old = v
    C = c+plate+2*cb
    v = (C*old+dt*g*s)/(C+dt*(g+2*gb))
    heat = dt*(2*g*(s-v)**2+gb*(2*v)**2)
    T += heat/1e-15
    close(r["electrode_V"]["a"],v)
    close(r["electrode_V"]["b"],-v)
    close(r["branches"][0]["out_C"],2*(cb*(v-old)+gb*dt*v))
    close(r["thermal"]["storage_J"],heat)
    close(r["thermal"]["cell_K"][0],T)
    close(r["total_balance_J"],0)
    print(v,heat,T)

case = t.bridge_example()
first,last = t.expose(**case)["history"]
for r in (first,last):
    close(r["total_balance_J"],0)
    close(r["charge_balance_C"],0)
    close(r["combined_balance_J"],0)
    close(sum(r["resistor_cell_J"]),r["resistor_J"])
    for e in r["terminals"].values():
        close(e["kcl_error_C"],0)
    print(r["branches"],r["total_balance_J"])
case["thermal"]["previous_K"] = first["thermal"]["node_K"]
case.update(previous_C=first["transport"]["carrier_C"],frames=case["frames"][1:])
for k,e in case["device"]["electrodes"].items():
    e.update(voltage_V=first["electrode_V"][k])
assert t.expose(**case)["history"]==[last]
