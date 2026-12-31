"""Archive synthetic held frames at a stretched camera and replay without Physics."""
from math import isclose
from sys import argv

from os_photonics import archive
from os_photonics.aperture_camera import solve
from os_photonics.camera_heat import return_surface
from os_photonics.camera_readout import extract
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
case["observations"] = None
for m in case["modes"]:
    m["path"]["steps"][-1]["detector"]["save_subpixels"] = True
nodes = [[x*80e-9,y*100e-9,(2000-x*60)*1e-9] for x,y in [(-1,-1),(1,-1),(1,1),(-1,1)]]
motion = [[x*.2,0,(z-2e-6)*.2] for x,y,z in nodes]
conversion = dict(subpixels=True,source="synthetic",kind="synthetic",
                  bands=[dict(wavelength_nm=w,absorptance=.8,heat_fraction=.25) for w in (500,600)])
frames = [dict(id=name,source="synthetic moved frame",kind="synthetic",split="holdout",
               shape=[1,1],csv_text=f"row,column,raw_DN\n0,0,{dn}\n")
          for name,dn in [("new1",86),("new2",87)]]
criterion = dict(holdout_ids=["new1","new2"],max_chi2=4,max_joint_chi2=6)
returned = return_surface(case,conversion=conversion,nodes_m=nodes,triangles=[[0,2,1],[0,3,2]],
                          displacement_m=motion,mesh_frame="bench",source="synthetic stretch",
                          tolerance_m=1e-12)
inputs = extract(returned,source="synthetic tilted camera stretched 20 percent in u")
inputs.update(calibration=case["calibration"],observations=frames,criterion=criterion,
              response=case["response"])
rows = [dict(id=name,request=dict(utility="camera_readout",arguments=data),
             paths=[["acceptance"],["signed_active_W"]])
        for name,data in [("complete",inputs),("missing",dict(inputs,response=None))]]
archive.write(argv[1],rows,source="synthetic moved receiver with fixed DN/W")
assert all(r["ok"] for r in archive.replay(argv[1],atol=0,rtol=0))
out = archive.read(argv[1],"complete")["result"]
assert archive.read(argv[1],"missing")["result"]["acceptance"]["status"]=="unresolved"
predicted = out["comparison"]["calibration"]["pixels"][0][0]["predicted_DN"]
print(predicted,out["acceptance"])
assert out["acceptance"]["status"]=="pass"
# Check against a separately resized detector, using the original flat-field area.
for m in case["modes"]:
    m["path"]["steps"][-1]["detector"]["pitch_nm"] = [240,200]
assert isclose(predicted,10+100*solve(**case)["equivalent_pixel_W"][0][0]/(200*(200e-9)**2))
