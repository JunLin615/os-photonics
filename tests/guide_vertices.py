"""Nonaffine transverse boundary, conservative heat, clamped native return."""
from itertools import permutations
import numpy as np
from os_photonics import hybrid_solid, hybrid_loop, hybrid_heat, port_receiver
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band = case["band"]
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-140,750])
drive = case["receiver"]
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-140,-140,750,750])
drive["lines"][0]["incident"][2] = [0,.001]
layer = band["parameters"]["layers"][0]
layer.update(shape=[2,2,2],nodes=10,column_index=[[3.48,.01]]*4)
settings = case["settings"]
target = settings["target"]
target.update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
host = np.array([[x,y,z] for z in (0,500) for y in (-125,0,125) for x in (-125,0,125)])*1e-9
cells = [[i,i+a,i+a+b,i+13] for i in (0,1,3,4) for a,b,c in permutations([1,3,9])]
solid = dict(kind="solid",frame="bench",nodes_m=host.tolist(),tetrahedra=cells,
             materials=[dict(E_Pa=1e9,nu=.2)],material_ids=[0]*24)
laws = settings["mechanics"]["laws"]

def run(extra,warp):
    u = np.zeros_like(host)
    u[:,0] = .002*host[:,0]+extra*abs(host[:,1])
    result = dict(kind="solid",frame="bench",stress_Pa=[[0]*6]*24,
                  displacement_m=u.tolist(),deformed_m=(host+u).tolist())
    report = hybrid_solid.return_band(band=band,groups=[list(range(24))],laws=laws,
        strain_kind="total",tolerance_m=1e-18,solid=solid,result=result,clip=True,warp=warp)
    output = port_receiver.heat(report=report,heat_fraction=.5,**drive)
    assert abs(output["covered_sections"][0]["quadrature_delta_W"]) < 1e-15
    mapping = hybrid_heat.assemble(report=report,target=target,heat_fraction=.5,**drive)
    assert mapping["status"]=="mapped"
    grid = output["grids"][0]
    if warp:
        vol = np.asarray(grid["cell_volume_m3"])
        np.testing.assert_allclose(vol,125*125*1.002*250e-27,rtol=1e-12)
        np.testing.assert_allclose(np.dot(vol,grid["generation_W_m3"]),sum(mapping["covered_heat_W"]),rtol=1e-12)
        local = hybrid_heat.band(report=report,index=0,heat_fraction=.5,**drive)["grid"]
        np.testing.assert_allclose(grid["generation_W_m3"],local["generation_W_m3"],rtol=1e-12)
        assert grid["vertices_m"] == local["vertices_m"]
        # Integrate the left half-width at x<0 for y in either row.
        expected = (125*1.002-62.5*extra)*125/150**2
        np.testing.assert_allclose(mapping["core_fraction"][:4:2],expected)
    return np.asarray(report["samples"][0]["S"])

delta = abs(run(0,True)-run(0,False)).max()
change = abs(run(.02,True)-run(.02,False)).max()
print(delta,change)
assert delta<1e-10 and change>1e-7
with np.testing.assert_raises_regex(ValueError,"monotone"):
    run(3,True)

del layer["column_index"]
layer.update(core_mask=[[True,False],[True,True]])
settings.update(transverse=True,follow_exit=False)
settings["mechanics"].update(clip=True,warp=True)
# Leave the exit transversely free to model local thermal bow.
settings["mechanics"]["solid"]["fixed"] = list(range(12))
case["physics_source"]="os-physics d63265d"
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
row = out["returned"]["report"]["samples"][0]
assert row["reference_planes_nm"]==drive["reference_planes_nm"]
assert row["facet_planes_nm"][-1]>500
grid = out["output_power"]["grids"][0]
assert grid["frame"]=="warped_section"
assert np.ptp(grid["cell_volume_m3"])>0
last = out["history"][-1]
assert abs(last["heat_W"]-last["environment_W"])<1e-14
print(last,row["facet_planes_nm"],grid["vertices_m"])
