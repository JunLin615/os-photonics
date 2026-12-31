"""Nonparallel end faces from axial displacement, with coherent receiver and heat."""
from os_photonics import hybrid_band, hybrid_heat, hybrid_solid, hybrid_sweep, port_receiver
from os_photonics.utilities import guide
import numpy as np

case = guide("hybrid_loop")["example"]
band = case["band"]
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-140,750],
            exterior_leads=dict(right=dict(k_core=.002)))
p = band["parameters"]
drive = case["receiver"]
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-140,-140,750,750])
drive["lines"][0]["incident"][2] = [0,.001]
layer = dict(p["layers"][0],shape=[2,2,2],nodes=12)
solid = case["settings"]["mechanics"]["solid"]
points = np.array(solid["nodes_m"])
u = np.zeros_like(points)
# Piecewise-linear tilt differing at the two end faces.
x,y,z = points.T
u[:,2] = np.where(z==0,.08*x+5e-9,.16*y+10e-9)
u[:,0] = .001*z
result = dict(kind="solid",frame="bench",displacement_m=u.tolist(),deformed_m=(points+u).tolist())
profile = hybrid_solid.relief(layer=layer,solid=solid,result=result,tolerance_m=1e-18,snap_nm=.001)
expected = hybrid_sweep.relief(layer=layer,entrance_nm=[[0,10]]*2,exit_nm=[[500]*2,[520]*2])
assert profile["layers"]==expected["layers"] and profile["planes_nm"]==[0,10,500,520]
assert abs(profile["ignored_transverse_nm"]-.5)<1e-12

def run(layers):
    p["layers"] = layers
    report = hybrid_band.solve(**band)
    data = port_receiver.heat(report=report,heat_fraction=.5,**drive)
    assert abs(data["receiver"]["lines"][0]["balance_W"])<1e-15
    return report,np.asarray(report["samples"][0]["S"]),sum(sum(s["heat_W"]) for s in data["covered_sections"])

report,S,total = run(profile["layers"])
target = dict(frame="bench",origin_m=[-125e-9,-125e-9,0],shape=[2,2,1],spacing_m=[125e-9,125e-9,520e-9])
mapping = hybrid_heat.assemble(report=report,target=target,heat_fraction=.5,keep_weights=True,column_weights=True,**drive)
np.testing.assert_allclose(mapping["core_fraction"],np.array([500,490,520,510])/520,rtol=1e-13)
np.testing.assert_allclose(sum(mapping["covered_heat_W"]),total,rtol=1e-12)
hot = hybrid_heat.return_band(cold=report,mapping=mapping,temperature_K=[310,320,330,340],
    materials=[dict(reference_K=300,valid_K=[300,400],dn_dK=.0002,dk_dK=0)]*3,transverse=True)
assert np.max(abs(np.array(hot["report"]["samples"][0]["S"])-S))>1e-5
# Independent decomposition with translated rectangular sections and no masks.
def part(length,width,center):
    return dict(layer,length_nm=length,guide=dict(layer["guide"],core_nm=width,center_nm=center))

_,ref,heat = run([part(10,[125,250],[-62.5,0]),part(490,[250,250],[0,0]),part(20,[250,125],[0,62.5])])
error = np.max(abs(ref-S))
print(error,total,heat)
assert error<1e-10 and abs(heat-total)<1e-15
with np.testing.assert_raises_regex(ValueError,"positive column"):
    hybrid_sweep.relief(layer=layer,entrance_nm=[[0,10]]*2,exit_nm=[[5]*2,[520]*2])
