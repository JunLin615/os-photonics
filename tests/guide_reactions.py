"""Linear guide end under a uniform axial pressure and a partial eccentric footprint."""
import numpy as np
from os_photonics import hybrid_loop, hybrid_solid
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
case["physics_source"] = "os-physics 4acfff9"
case["band"]["frequencies_Hz"] = ["194e12"]
case["receiver"]["lines"] = case["receiver"]["lines"][:1]
settings = case["settings"]
solid = settings["mechanics"]["solid"]
solid["materials"][0].update(nu=0,alpha_per_K=0)
settings["mechanics"]["clip"] = True
settings["target"].update(shape=[1,1,5],spacing_m=[250e-9,250e-9,125e-9])
law = dict(source="synthetic",reference_z_m=500e-9,preload_Pa=1e5,slope_Pa_m=1e12,tolerance_Pa=.01,
           table=[[0,2e-7],[2e5,1e-8]],unilateral=dict(support_N_m=.125,gap_k_W_mK=.1,tolerance_m=1e-12))
patch = dict(boundary=1,max_shift_m=1e-9,xy_m=[-125e-9,-125e-9,125e-9,125e-9],
             pressure_law=law,reaction_triangles=[[4,5,7],[4,6,7]])
settings.update(transverse=True,section_k_W_mK=[[2,1]],contact_patches=[patch])
out = hybrid_loop.solve(**case)
assert out["status"]=="converged",out["status"]
area = (250e-9)**2
pressure = 1e5/(1+1e12*(area/.125+500e-9/70e9))
motion = -pressure*500e-9/70e9
step = out["history"][-1]["contacts"][0]
np.testing.assert_allclose(step["pressure_Pa"],pressure,rtol=1e-7)
u = np.array(out["returned"]["mechanical"]["displacement_m"])
np.testing.assert_allclose(u[4:,2],motion,rtol=1e-7)
force = -pressure*area
np.testing.assert_allclose(np.array(out["returned"]["solid"]["loads_N"])[4:,2],force*np.array([2,1,1,2])/6)
assert "loads_N" not in solid
print(pressure,motion,force)
layers = case["band"]["parameters"]["layers"]
half = dict(step,xy_m=[0,-125e-9,125e-9,125e-9],projected_area_m2=area/2,reaction_z_N=force/2)
base = np.zeros((8,3))
base[2,1] = .001
def apply(p):
    return hybrid_solid.contact_loads(solid=dict(solid,loads_N=base.tolist()),contacts=[p],layers=layers,tolerance_m=1e-18)
loaded = apply(half)
np.testing.assert_allclose(loaded["patches"][0]["moment_Nm"][1],-force/2*62.5e-9)
assert loaded["solid"]["loads_N"][2][1]==.001
with np.testing.assert_raises_regex(ValueError,"cover"):
    apply(dict(half,reaction_triangles=[[4,5,7]]))
