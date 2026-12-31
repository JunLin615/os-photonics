"""Synthetic swept frustum, uniform limit and moving thermal feedback."""
import numpy as np
from os_photonics import hybrid_band, hybrid_heat, port_receiver, hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
band = case["band"]
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-140,750])
drive = case["receiver"]
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-140,-140,750,750])
drive["lines"][0]["incident"][2] = [0,.001]
layer = band["parameters"]["layers"][0]
layer.update(shape=[1,1,2],nodes=12,column_index=[[3.48,.01]])
mesh = np.array([[[x,y] for x in (-125,125)] for y in (-125,125)])
settings = case["settings"]
target = settings["target"]
target.update(shape=[2,2,3],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,180e-9])

def run():
    report = hybrid_band.solve(**band)
    saved = port_receiver.heat(report=report,heat_fraction=.5,**drive)
    assert abs(saved["covered_sections"][0]["quadrature_delta_W"])<1e-15
    local = hybrid_heat.band(report=report,index=0,heat_fraction=.5,**drive)["grid"]
    grid = saved["grids"][0]
    np.testing.assert_allclose(local["generation_W_m3"],grid["generation_W_m3"])
    return report,np.array(report["samples"][0]["S"]),grid

_,straight,_ = run()
layer.update(faces_nm=[mesh.tolist()]*3)
_,constant,_ = run()
error = abs(straight-constant).max()
assert error<1e-10
layer.update(faces_nm=[(mesh*s).tolist() for s in (1,1.05,1.1)])
report,taper,grid = run()
assert abs(taper-straight).max()>1e-4
assert grid["frame"]=="swept_section"

def volume(z):
    return 250**2*(z+.1*z**2/500+.01*z**3/(3*500**2))*1e-27

np.testing.assert_allclose(grid["cell_volume_m3"],np.diff(volume(np.array([0,250,500]))),rtol=1e-13)
mapped = hybrid_heat.assemble(report=report,target=target,heat_fraction=.5,keep_weights=True,column_weights=True,**drive)
assert mapped["status"]=="mapped"
expected = np.diff(volume(np.array([0,180,360,500])))/4
np.testing.assert_allclose(mapped["core_fraction"],np.repeat(expected,4)/np.prod(target["spacing_m"]),rtol=1e-13)
w = np.zeros(12)
for i,f in mapped["sections"][0]["column_weights"][0]:
    w[i] += f
np.testing.assert_allclose(w,np.repeat(expected,4)/volume(500),rtol=1e-13)
total = np.dot(grid["cell_volume_m3"],grid["generation_W_m3"])
np.testing.assert_allclose(total,sum(mapped["covered_heat_W"]),rtol=1e-13)
print(error,abs(taper-straight).max(),total)
small = dict(target,origin_m=[-137e-9,-150e-9,0])
assert hybrid_heat.assemble(report=report,target=small,heat_fraction=.5,**drive)["status"]=="partial"
layer["faces_nm"][-1] = mesh[::-1].tolist()
with np.testing.assert_raises_regex(ValueError,"monotone"):
    run()

def refined(n):
    layer.update(shape=[1,1,n],faces_nm=[(mesh*s).tolist() for s in np.linspace(1,1.1,n+1)])
    return run()[1]

four,eight = refined(4),refined(8)
print(abs(four-taper).max(),abs(eight-four).max())
assert abs(eight-four).max()<abs(four-taper).max()
del layer["faces_nm"],layer["column_index"]
layer.update(shape=[1,1,2])
case["physics_source"]="os-physics 56cec0a"
settings.update(transverse=True,follow_solid_m=1e-15)
settings["mechanics"].update(clip=True,warp="axial")
settings["mechanics"]["solid"]["fixed"] = list(range(12))
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
grid = out["output_power"]["grids"][0]
assert grid["frame"]=="swept_section"
assert np.ptp(grid["cell_volume_m3"])>0
last = out["history"][-1]
assert abs(last["heat_W"]-last["environment_W"])<1e-14
assert out["output_drive"]["reference_planes_nm"]==drive["reference_planes_nm"]
print(last)
