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
