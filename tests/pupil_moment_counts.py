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
conditional = solve(**args,conditional=True)
a,b = conditional["power_W"]
assert lo<a<.25<b<hi
blank = [dict(row,T=0,C=0) for row in frames]
assert solve(**dict(args,frames=blank),conditional=True)["state0"]==[0.,1.]
# Net ratio 3:1 can be far from raw share after adding blocked counts.
bright = [dict(row,T=1000000,C=1000000,dark=dict(row["dark"],T=2500000,C=7500000))
          for row in frames]
result = solve(**dict(args,frames=bright),conditional=True)
assert all(x<=.5<=y and y-x<.08 for x,y in result["observed"])
print("Conditional ratio, low count and high background checked")

from os_photonics.pupil_moment_channel import solve as read, design
polynomial = dict(model,moments=[.5,0,0,.5,0,0],multipliers_W=[1,0,1,1,0,-1])
plan = design(**polynomial)
assert plan["scale_W"]=="1" and plan["offset_W"]=="1" and plan["nominal_contrast"]=="0"
pooled = dict(args,model=polynomial,gain=[1,1],contrast_error=0,
              frames=[dict(id=row["id"],T=10**12,C=10**12,dark=row["dark"]) for row in frames])
output = read(**pooled)
assert output["pooled"]["T"]==2*10**12
lo,hi = output["power_W"]
assert lo<.249 and hi>.251 and hi-lo<.00201
lower,upper = read(**dict(pooled,contrast_error=.01))["power_W"]
assert abs((lo-lower)-.01)<1e-12 and abs((upper-hi)-.01)<1e-12
assert read(**dict(pooled,independent_response=False))["status"]=="unresolved"
print("Calibrated polynomial and pooled high-count totals checked")

from os_photonics.pupil_channel_lines import solve as lines
standards = []
for state in (0,1,"tail"):
    for x in ([None] if state=="tail" else [-1,-.5,.5,1,0]):
        value = 0 if x is None else (1-2*state)*x*x
        key = str(len(standards))
        standards.append(dict(state=state,x=x,id=key,T=int(5e7*(1+value)),C=int(5e7*(1-value)),
                              dark=dict(id="d"+key,T=0,C=0,duration_ratio=10),
                              split="holdout" if x==0 else "fit"))
example = dict(pooled,frames=standards,known_states=True,cubic=True,maximum=.05,
               model=dict(polynomial,moments=[.5,0,0,0,.5,0,0,0],multipliers_W=[1,0,1,0,1,0,-1,0]))
del example["contrast_error"]
assert lines(**dict(example,cubic=False))["status"]=="unresolved"
reply = lines(**example)
assert reply["status"]=="outer_only" and 0<reply["weighted"]<=reply["uniform"]
standards[4]["T"] = 0
assert lines(**example)["status"]=="holdout_mismatch"
print("Known polynomial, held corruption and missing cubic assumption checked")

shared = dict(args, common_gain=True, outward=True)
gain_frames = [dict(f, gain=[.7, 1.3]) for f in frames]
result = solve(**dict(shared, frames=gain_frames))
g, h = result["common_gain"]
assert .95 < g <= 1 <= h < 1.05
assert solve(**dict(shared, frames=[dict(frames[0], gain=[.8, .9]), frames[1]]))["status"] == "gain_mismatch"
assert solve(**dict(shared, frames=blank))["common_gain"] == [1., 1.]

timed = dict(shared, frames=gain_frames, common_gain=False, times_s={"0": 0, "1": 1})
assert solve(**timed, gain_rate_per_s=0)["power_W"] == result["power_W"]
assert solve(**timed, gain_rate_per_s=1)["power_W"] == solve(**dict(args, frames=gain_frames, outward=True))["power_W"]
assert solve(**dict(timed, times_s={"0": 1, "1": 1}), gain_rate_per_s=10)["power_W"] == result["power_W"]
