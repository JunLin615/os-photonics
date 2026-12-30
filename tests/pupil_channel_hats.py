"""Uniform spectra, a balanced tail and a quadratic detector."""
from os_photonics.pupil_channel_hats import solve

# Hat means of x² on [-1,1] are both 1/3. The actual detector has
# an extra 0.01 on both states. Core mass is 0.75.
model = dict(source="uniform",nominal_W=[.25,.25],residual_W=.001,
             moments=["3/8",0,"1/8"]*2,multipliers_W=[0,0,1,0,0,-1])
frames = []
for j in (0,1,"tail"):
    for i in ([None] if j=="tail" else [0,1]):
        y = 0 if i is None else (1-2*j)/3+.01
        key = str(len(frames))
        frames.append(dict(id=key,state=j,hat=i,T=round(3e9*(1+y)),C=round(3e9*(1-y)),
                           dark=dict(id="d"+key,T=0,C=0,duration_ratio=10)))
case = dict(source="analytic",kind="synthetic",risk=.01,model=model,gain=[1,1],
            independent_response=True,balanced_kernel=True,stationary=True,stable_dark=True,
            simultaneous=True,independent_poisson=True,unsaturated=True,
            known_states=True,matched_hats=True,frames=frames,knots=[-1,1],
            powers=[["3/16","3/16"]]*2,maximum=.05,peak_error=.02)
result = solve(**case)
assert result["status"]=="outer_only"
lo,hi = result["contrast_error"]
assert .006<lo<.0075<hi<.009
assert result["modulation_radius"]==.00075
assert solve(**dict(case,peak_error=None))["modulation_radius"]==.075
assert solve(**dict(case,peak_error=.001))["status"]=="peak_mismatch"
assert solve(**dict(case,matched_hats=False))["status"]=="unresolved"
for change in (dict(powers=[[0,0]]*2),dict(frames=[frames[1]]+frames[1:])):
    try:
        solve(**dict(case,**change))
    except ValueError:
        continue
    raise AssertionError("accepted unmatched masses or a duplicate frame")
print("Broad standards, modulation, unsupported response and invalid inputs checked")


def tilted(signs):
    # On a rising hat E[x]=1/3, E[x²]=1/3 and E[x³]=1/5.
    for row in frames[:-1]:
        side = 2*row["hat"]-1
        s = .2*signs[row["state"]]
        y = (1-2*row["state"])*(1/3+s*side/5)/(1+s*side/3)
        row.update(T=round(3e9*(1+y)),C=round(3e9*(1-y)))


tilted([1,1])
tilt_case = dict(case,peak_error=0,slope=[-.2,.2],shared_slope=True)
fit = solve(**tilt_case)
assert fit["status"]=="outer_only" and fit["slope_hull"][0]>.19
assert fit["slope_hull"][1]==.2 and fit["contrast_error"][0]<0<fit["contrast_error"][1]
tilted([1,-1])
assert solve(**tilt_case)["status"]=="slope_mismatch"
assert solve(**dict(tilt_case,shared_slope=False))["status"]=="outer_only"
print("Normalized slopes, shared conflict and independent alternative checked")
