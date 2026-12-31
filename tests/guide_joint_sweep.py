"""Swept moving joints with independent geometric moment and affine controls."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.utilities import guide

audit = runpy.run_path(str(Path(__file__).parents[1]/"examples/read_guide_loop.py"))["audit"]
case = guide("hybrid_loop")["example"]
band,drive,settings = (case[key] for key in ("band","receiver","settings"))
band.update(frequencies_Hz=["194e12"],exterior_planes_nm=[-250,750])
layer = band["parameters"]["layers"][0]
layer.update(nodes=8)
drive.update(lines=[drive["lines"][0]],reference_planes_nm=[-250,-250,750,750])
mech = settings["mechanics"]
for key in ("groups","laws","strain_kind"):
    mech.pop(key)
mech.update(relief_snap_nm=.001)
mech["solid"]["materials"][0]["alpha_per_K"] = .001
settings.update(save_previous_grid=True)
settings["thermal"]["faces"] = {"x-":dict(temperature_K=300),"x+":dict(temperature_K=315)}
settings["target"].update(shape=[2,1,4],spacing_m=[125e-9,250e-9,130e-9])
case["physics_source"] = "os-physics 51155b9"
layer.update(length_nm=200)
other = dict(layer,length_nm=300,guide=dict(layer["guide"],n_core=3.42),k_core=.015)
band["parameters"]["layers"].append(other)
settings["materials"].append(dict(settings["materials"][0],dn_dK=.002))
from os_photonics import hybrid_solid
solid = mech["solid"]
host = np.asarray(solid["nodes_m"])
motion = host*np.array([.01,-.005,.02])
motion[:,0] += .04*host[:,2]
saved = dict(kind="solid",frame="bench",displacement_m=motion.tolist(),
             deformed_m=(host+motion).tolist())
profile = hybrid_solid.relief_stack(layers=[layer,other],solid=solid,result=saved,
                                    tolerance_m=1e-16,snap_nm=None,sweep=True)
for i,faces in enumerate(profile["swept_faces_nm"]):
    a,b = profile["planes_nm"][i:i+2]
    for z,f in zip(np.linspace(a,b,3),np.asarray(faces)):
        np.testing.assert_allclose(f[:,:,0],np.tile(np.arange(-125,126,125)*1.01+.04*z/1.02,(2,1)),atol=1e-10)
        np.testing.assert_allclose(f[:,:,1],np.tile([[-125*.995],[125*.995]],(1,3)),atol=1e-10)

mech.update(relief_sweep=True)
solid["fixed"] = list(range(12))
settings["target"].update(shape=[2,2,4],origin_m=[-150e-9,-150e-9,0],spacing_m=[150e-9,150e-9,130e-9])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
check = audit(out,settings)
print(check)
assert abs(check["generation_minus_bath_W"])<1e-14
assert abs(check["transfer_difference_W"])<1e-15
state = out["returned"]
profile = state["report"]["relief"]
meshes = profile["swept_faces_nm"]
assert all(a[-1]==b[0] for a,b in zip(meshes,meshes[1:]))
assert np.max(abs(np.asarray(meshes[0][0])-meshes[-1][-1]))>.1
print(profile["planes_nm"],state["mean_K"],meshes[-1][-1])
assert any(len(set(owners))>1 and -1 not in owners for owners in profile["column_sections"])
# Independent shoelace area and Simpson's rule in depth, quadratic for linear motion.
def area(face):
    q = face[[0,0,1,1]]
    p = np.stack((q[0,:-1],q[1,1:],q[2,1:],q[3,:-1]))
    x,y = p.transpose(2,0,1)
    return .5*(x*np.roll(y,-1,axis=0)-y*np.roll(x,-1,axis=0)).sum(axis=0)
volume = 0.
for dz,faces,owners,slab in zip(np.diff(profile["planes_nm"]),np.asarray(meshes),
                                 profile["column_sections"],out["mapping"]["slabs"]):
    dv = sum(area(a)+4*area((a+b)/2)+area(b) for a,b in zip(faces,faces[1:]))*dz/(6*(len(faces)-1))
    np.testing.assert_allclose(slab["column_volume_m3"],dv*1e-27,rtol=1e-12)
    volume += dv[np.asarray(owners)>=0].sum()
np.testing.assert_allclose(sum(out["mapping"]["core_fraction"])*150**2*130,volume,rtol=1e-12)
