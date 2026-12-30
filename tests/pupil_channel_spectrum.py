"""Analytic x and x² means under tilted rising and falling hats."""
from os_photonics.pupil_channel_spectrum import solve


def frames(s,t):
    for j in (0,1):
        for i in (0,1):
            z = 2*i-1
            for k,y in enumerate(((z+s)/(3+s*z),(1/3+t*z/5)/(1+t*z/3)),1):
                name = f"r{j}{i}{k}"
                yield dict(id=name,state=j,hat=i,moment=k,T=round(2e9*(1+y)),C=round(2e9*(1-y)),
                           dark=dict(id="d"+name,T=0,C=0,duration_ratio=10))


case = dict(source="two hats",kind="synthetic",risk=.01,gain=[1,1],prior=[-.5,.5],
            stationary=True,stable_dark=True,simultaneous=True,independent_poisson=True,
            unsaturated=True,matched_hats=True,verified_split=True,knots=[-1,1])
fit = solve(**case,frames=list(frames(.25,.25)))
a,b = fit["slope"]
assert .249<a<.25<b<.251
held = solve(**case,frames=list(frames(.25,-.25)))
assert held["status"]=="holdout_mismatch" and held["fit"]==fit["slope"] and "slope" not in held
assert solve(**case,frames=list(frames(.25,.25))[:4]+list(frames(-.25,-.25))[4:])["status"]=="slope_mismatch"
assert solve(**dict(case,verified_split=False),frames=list(frames(.25,.25)))["status"]=="unresolved"
try:
    solve(**case,frames=list(frames(0,0))[:4]*2)
except ValueError:
    pass
else:
    raise AssertionError("duplicate frames")
print("Count tilt, independent holdout, incompatible states and duplicate frames checked")
