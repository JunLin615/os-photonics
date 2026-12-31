"""Synthetic displacement on a tilted sensor, sampled by OS Physics."""
from math import isclose
from os_photonics.aperture_camera import solve
from os_photonics.camera_heat import return_pose
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
for m in case["modes"]:
    m["path"]["steps"][-1]["detector"]["save_subpixels"] = True
conversion = dict(subpixels=True, source="synthetic thermalization", kind="synthetic",
                  bands=[dict(wavelength_nm=w, absorptance=.8, heat_fraction=.25)
                         for w in [500,600]])
nodes = [[x*80e-9,y*100e-9,(2000-x*60)*1e-9] for x,y in [(-1,-1),(1,-1),(1,1),(-1,1)]]
# Quarter turn about bench Z with a 100 nm axial shift.
motion = [[-y-x,x-y,100e-9] for x,y,z in nodes]
args = dict(conversion=conversion, nodes_m=nodes, triangles=[[0,2,1],[0,3,2]],
            displacement_m=motion, mesh_frame="bench", source="synthetic imposed",
            tolerance_m=1e-12, max_residual_m=1e-12, observations=None)
result = return_pose(case, **args)
assert result["status"] == "propagated"
assert result["surface"]["covered_indices"] == list(range(16))
partial = return_pose(case, **dict(args, triangles=[[0,2,1]]))
assert partial["reason"] == "missing_displacement"
warped = return_pose(case, **dict(args, displacement_m=motion[:3]+[[0,0,0]]))
assert warped["reason"] == "nonrigid"
for m in case["modes"]:
    frame = m["path"]["steps"][-1]["frame"]
    assert frame["origin_nm"] == [0,0,2000]
    frame.update(origin_nm=[0,0,2100], u=[0,.8,-.6], v=[-1,0,0])
case.update(observations=None)
expected = solve(**case)["signed_active_W"]
actual = result["camera"]["signed_active_W"]
assert isclose(actual, expected, rel_tol=1e-10)
print(result["reference"]["signed_active_W"], actual, result["peak_residual_m"])
