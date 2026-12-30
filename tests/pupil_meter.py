"""Synthetic meter inversion on a fully polarized two-knot state."""
from os_photonics.pupil_meter import compare

def frame(key,split):
    return dict(id=key,split=split,T=750000,C=250000,component="V",order=0,
                dark=dict(id="off"+key,T=0,C=0,duration_ratio=4),visibility=[.5,.5])

model = dict(source="synthetic",kind="synthetic",offsets_nm=[-1,1],scale_nm=1,anchor_nm=500,
             mixture_axes=[[0,0,1],[0,0,-1]],knot_fractions=[.5,.5],compensation_nm=499,
             response_W=[1,0,1,0],frames=[frame("a","fit"),frame("b","holdout")],
             risk=.01,stationary=True,core_only=True,stable_dark=True,balanced_gain=True,
             simultaneous=True,unsaturated=True,independent_poisson=True)
result = compare(**model)
assert result["status"]=="not_excluded" and result["fit"]["residual_W"][1]==1
assert result["holdout"][0]["share"][1]==.75
assert compare(**dict(model,balanced_gain=False))["status"]=="unresolved"
for option in (dict(compensation_nm=500),dict(scale_nm=.99),
               dict(frames=[frame("a","fit"),frame("a","holdout")])):
    try:
        compare(**dict(model,**option))
    except ValueError:
        continue
    raise AssertionError(option)
print("Meter checks passed")

from os_photonics.pupil_standard import solve
def line(key,x,split):
    return dict(id=key,x=x,split=split,T=1000000,C=1000000,
                dark=dict(id="off"+key,T=0,C=0,duration_ratio=10))
calibration = dict(source="synthetic",kind="synthetic",risk=.01,independent=True,power_monitor=True,
                   stable_response=True,stable_dark=True,simultaneous=True,unsaturated=True,independent_poisson=True,
                   slope=[0,0],amplitude=[1,1],frames=[line("x",0,"fit"),line("y",1,"holdout")])
joint = solve(meter=model,calibration=calibration)
assert joint["status"]=="above" and joint["residual_W"]==result["fit"]["residual_W"]
assert joint["witness"]["slope"]=="0" and joint["witness"]["amplitude"]=="1"
assert solve(meter=model,calibration=dict(calibration,independent=False))["status"]=="unresolved"

# The efficiency can exceed one inside the band even when both
# endpoints are passive.
try:
    solve(meter=dict(model,compensation_nm=501),calibration=dict(calibration,curvature=[-.1,-.1]))
except ValueError:
    pass
else:
    raise AssertionError("interior nonpassivity")

# A zero-order polarization reading alone does not localize total power.
free = dict(model,knot_fractions=None)
unlocalized = compare(**free)
assert unlocalized["knot_bounds"]==[[0.,1.],[0.,1.]]
assert solve(meter=free,calibration=calibration)["knot_bounds"]==unlocalized["knot_bounds"]
intensity = dict(frame("i","fit"),component="I",order=1,T=500000,C=500000,visibility=[1,1])
localized = compare(**dict(free,frames=free["frames"]+[intensity]))
assert all(.48<a<=.5<=b<.52 for a,b in localized["knot_bounds"])
