"""Analytic residual, signed inversion and acquisition failures."""
from fractions import Fraction as F
from os_photonics.pupil_channel_smooth import solve, _peak
from os_photonics.pupil_moment_channel import solve as read

# Two uniform half-mass sources, q = ±x². Both receive + (1-x²)/8.
# The signed calibration error integrates to 1/12, with |error''|=1/4.
model = dict(source="uniform",nominal_W=[.25,.25],residual_W=0,
             moments=["1/2",0,"1/6",0]*2,multipliers_W=[0,0,1,0,0,0,-1,0])
frames = []
for state in (0,1,"tail"):
    for x in ([None] if state=="tail" else [i/4 for i in range(-4,5)]+[.125]):
        value = 0 if x is None else (1-2*state)*x*x+(1-x*x)/8
        key = str(len(frames))
        frames.append(dict(id=key,state=state,x=x,T=int(5e9*(1+value)),C=int(5e9*(1-value)),
                           dark=dict(id="d"+key,T=0,C=0,duration_ratio=10),
                           split="holdout" if x==.125 else "fit"))
common = dict(source="analytic",kind="synthetic",risk=.01,model=model,gain=[1,1],
              independent_response=True,balanced_kernel=True,stationary=True,stable_dark=True,
              simultaneous=True,independent_poisson=True,unsaturated=True)
case = dict(common,known_states=True,frames=frames,knots=[-1,1],powers=[[.25,.25]]*2,
            maximum=0,curvature=.25)
result = solve(**case)
assert result["status"]=="outer_only"
assert .125<=result["peak_error"]<.126
# Asymmetric interior vertex of t/2 + t(1-t) at 3/4.
assert _peak([0,1],[[0,0],[0,F(1,2)]],F(2))==F(9,16)
assert _peak([0,1],[[-1,0],[0,F(1,2)]],F(0))==1
assert _peak([0,1],[[0,0],[0,0]],F(20))==2
lo,hi = result["contrast_error"]
assert .07<lo<1/12<hi<.09
assert solve(**dict(case,curvature=None))["status"]=="unresolved"
assert solve(**dict(case,curvature=0))["status"]=="curvature_mismatch"
pair = [dict(id="science",T=13*10**9,C=11*10**9,dark=dict(id="off",T=0,C=0,duration_ratio=10))]
a,b = read(**common,frames=pair,contrast_error=[lo,hi])["power_W"]
assert a<.25<b and b-a<.01
frames[9].update(T=10**9,C=9*10**9)
assert solve(**case)["status"]=="holdout_mismatch" and "peak_error" not in solve(**case)
try:
    solve(**dict(case,powers=[[.25,.25],[.25,.24]]))
except ValueError:
    pass
else:
    raise AssertionError("accepted inconsistent nominal masses")
print("Quadratic residual, signed inversion, invalid moments and held conflict checked")
