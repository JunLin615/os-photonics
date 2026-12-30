"""Two-state independent balanced readout and total-power constraint."""
from os_photonics.pupil_moment_counts import solve

frames = [dict(id=str(i),state=i,order=0,T=750000,C=250000,gain=[1,1],
               dark=dict(id="d"+str(i),T=0,C=0,duration_ratio=10)) for i in (0,1)]
model = dict(source="constant sum",nominal_W=[.25,.25],residual_W=.001,
             multipliers_W=[1,1],moments=["1/2","1/2"])
args = dict(source="synthetic",kind="synthetic",risk=.01,frames=frames,model=model,
            independent_response=True,balanced_kernel=True,stationary=True,stable_dark=True,
            simultaneous=True,independent_poisson=True,unsaturated=True)
assert solve(**args)["power_W"]==[.249,.251]
assert solve(**dict(args,independent_response=False))["status"]=="unresolved"
assert solve(**dict(args,frames=[dict(row,T=100000) for row in frames]))["status"]=="moment_mismatch"
model["multipliers_W"] = [-1,1]
lo,hi = solve(**args)["power_W"]
assert lo<.249 and hi>.251
print("Known total, unsupported calibration and incompatible counts checked")
