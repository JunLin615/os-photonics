"""Independent plate capacitor and two-cell implicit drift checks."""
from math import isclose
from scipy.constants import epsilon_0
from os_photonics import tetra_bias

mesh = dict(vertices_nm=[[0,0,0],[1000,0,0],[0,1000,0],[0,0,1000]],
            tetrahedra=[[0,1,2,3]],regions=["a"],
            boundaries=dict(left=[[0,1,3]],right=[[0,2,3]],wall=[[1,2,3],[0,1,2]]))
left = dict(voltage_V=1,speed_m_s=100,reservoir_C_m3=10)
right = dict(left,voltage_V=0,reservoir_C_m3=0)
args = dict(mesh=mesh,dt_s=1e-9,previous_C=[0],generated_A=[0],sign=1,fixed_C=[0],
    epsilon_r=[2],mobility_m2_Vs=[.001],diffusivity_m2_s=[0],recombination_s=None,
    electrodes=dict(left=left,right=right),tolerance_V=1e-11)
cap = epsilon_0*2*.5e-12/.25e-6
q = 10*.5e-12*100*1e-9/(1+2*.5e-12*100*1e-9/(1e-18/6))
for sign in (1,-1):
    out = tetra_bias.step(**dict(args,sign=sign))
    assert isclose(out["potential_V"][0],.5+sign*q/(2*cap),rel_tol=1e-12)
    assert isclose(out["field_initial_J"],cap/4)
    print(out["field_final_J"]-cap/4,q*q/(4*cap),out["balance_J"])
    assert isclose(out["field_final_J"]-cap/4,q*q/(4*cap))
    assert abs(out["balance_J"])<1e-31
    assert abs(sum(t["supply_C"] for t in out["terminals"].values()))<1e-31
    print(out["potential_V"],out["supply_J"],out["field_work_J"],out["balance_J"])
assert tetra_bias.step(**args,max_iterations=1)["status"]=="unresolved"
mesh["vertices_nm"].append([0,0,-1000])
mesh["tetrahedra"].append([0,1,2,4])
mesh["regions"].append("b")
mesh["boundaries"].update(right=[[0,2,4]],wall=[[1,2,3],[0,2,3],[1,2,4],[0,1,4]])
left["speed_m_s"] = right["speed_m_s"] = 0
args.update(previous_C=[1e-19,0],fixed_C=[0,0],generated_A=[0,0],epsilon_r=[2,2],
            mobility_m2_Vs=[.001]*2,diffusivity_m2_s=[0,0])
r = tetra_bias.step(**args)
x,y = r["potential_V"]
a,b = r["transport"]["carrier_C"]
assert isclose(b,(x-y)/.5e-6*.001*.5e-12*1e-9*a/(1e-18/6))
assert isclose(x-y,.5+(a-b)/(2*cap))
assert abs(r["balance_J"])<1e-31
print(x,y,b,r["balance_J"])

job = tetra_bias.example()
full = tetra_bias.expose(**job)
first,second = full["history"]
assert isclose(first["generated_A"][0],.5e-8*600e-9*1.602176634e-19/(6.62607015e-34*299792458))
assert tetra_bias.expose(device=job["device"],previous_C=first["transport"]["carrier_C"],
                         frames=job["frames"][1:])["history"]==[second]
assert max(abs(x["balance_J"]) for x in full["history"])<1e-31
# Original weak injection case. Compare directly accumulated energy increments.
one = tetra_bias.example()["device"]["mesh"]
one["vertices_nm"].pop()
one.update(tetrahedra=[[0,1,2,3]],regions=["a"],boundaries=dict(
    left=[[0,1,3]],right=[[0,2,3]],wall=[[1,2,3],[0,1,2]]))
weak = tetra_bias.step(mesh=one,dt_s=1e-9,previous_C=[0],generated_A=[0],sign=1,fixed_C=[0],
    epsilon_r=[2],mobility_m2_Vs=[.001],diffusivity_m2_s=[0],recombination_s=None,
    electrodes=dict(left=dict(left,speed_m_s=100,reservoir_C_m3=1),
                    right=dict(right,speed_m_s=100)),tolerance_V=1e-11)
assert isclose(weak["field_change_J"],(q/10)**2/(4*cap))
