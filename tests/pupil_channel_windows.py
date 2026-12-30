"""Uniform windows, endpoint-invisible parabolas and exact mean curvature lower bounds."""
from os_photonics.pupil_channel_smooth import solve

model = dict(source="uniform",nominal_W=[0,0],residual_W=0,moments=["1/2",0,"1/6"]*2,
             multipliers_W=[0,0,1,0,0,-1])


def frame(key,y,**extra):
    return dict(id=key,T=round(1e11*(1+y)),C=round(1e11*(1-y)),**extra,
                dark=dict(id="d"+key,T=0,C=0,duration_ratio=10))


# q=±x². For state 0 add (1-x²)/4 only on a separate window run.
# All point counts stay unchanged. This isolates a conflict with the
# endpoint chord, without testing a simultaneous global fit.
rows = [frame("tail",0,state="tail",x=None,split="fit")]
for j in (0,1):
    for x in (-1,0,1):
        rows.append(frame(f"p{j}{x}",(1-2*j)*x*x,state=j,x=x,split="fit" if x else "holdout"))
case = dict(source="quadratic",kind="synthetic",risk=.01,model=model,gain=[1,1],
            independent_response=True,balanced_kernel=True,stationary=True,stable_dark=True,
            simultaneous=True,independent_poisson=True,unsaturated=True,known_states=True,
            frames=rows,knots=[-1,1],powers=[[.25,.25]]*2,maximum=0,curvature=.49,
            bands=[frame("w",.5,state=0,window=[-1,1])],uniform_windows=True)
bad = solve(**case)
assert bad["status"]=="window_mismatch" and "peak_error" not in bad
assert .499<bad["curvature_min"]<.5 and bad["bands"][0]["conflict"]
assert solve(**dict(case,curvature=.5))["status"]=="outer_only"
assert solve(**dict(case,uniform_windows=False))["status"]=="unresolved"
for change in (dict(id="tail"),dict(window=[0,1]),dict(state=False)):
    try:
        solve(**dict(case,bands=[dict(case["bands"][0],**change)]))
    except ValueError:
        continue
    raise AssertionError("invalid window metadata")
print("Uniform spectra, endpoint curvature floor, held endpoint and frame IDs checked")

# On [0,1], q=±x². For state 1 add 0.1*(1+x). A rising ramp gives
# -1/2 + .1*5/3 and a falling ramp gives -1/6 + .1*4/3.
points = [rows[0]]
for j in (0,1):
    for x in (-1,0,.5,1):
        y = (1-2*j)*x*x+j*.1*(1+x)
        points.append(frame(f"r{j}{x}",y,state=j,x=x,split="holdout" if x==.5 else "fit"))
ramps = [frame("up",-.5+.1*5/3,state=1,window=[0,1],tilt=1),
         frame("down",-1/6+.1*4/3,state=1,window=[0,1],tilt=-1)]
test = dict(case,frames=points,bands=ramps,curvature=0,uniform_windows=False,affine_windows=True)
assert solve(**test)["status"]=="outer_only"
assert solve(**dict(test,affine_windows=False,uniform_windows=True))["status"]=="unresolved"
assert solve(**dict(test,bands=[dict(r,tilt=-r["tilt"]) for r in ramps]))["status"]=="window_mismatch"
try:
    solve(**dict(test,bands=[dict(ramps[0],tilt=1.1)]))
except ValueError:
    pass
else:
    raise AssertionError("accepted negative spectral weights")
print("Both affine windows and mismatched centroid checked")
