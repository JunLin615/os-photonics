"""Double-aperture control and a comparison to published processed values."""
import json
import subprocess
import sys
from os_photonics.additivity import sigma, solve

# Mielenz (1972), Table 3, first determination, selected processed entries.
# Input ratios and tabulated additive corrections use a scale of 1e-4.
case = dict(source="https://doi.org/10.6028/jres.076A.040 Table 3, first determination",
            wavelength_nm=525,reference="reference photocurrent 3e-7 A",
            equal_incoherent=True,unsaturated=True,
            knots=[[j/5,y*1e-4,0] for j,y in enumerate([.25,.91,1.97,3.45,5.34],1)],
            apparent_T=[.2,.5,.9])
replay = solve(**case)
reported = [1.38e-4,2.67e-4,1.21e-4]
errors = [r["additive"]-reference for r,reference in zip(replay["estimates"],reported)]
assert max(map(abs,errors))<3e-6 and max(map(abs,errors))>1e-6
assert json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.additivity"],
                  input=json.dumps(case),text=True))==replay
print(json.dumps(dict(additivity=replay,residuals=errors)))

# Independent nonlinear current law with a common dark signal.
def current(x):
    return 10+1e5*x*(1+.03*x)


def trial(n,radius):
    knots = []
    for j in range(1,n+1):
        x = j/n
        s = sigma(current(x/2),current(x/2),current(x),current(0))
        knots.append([x,s,radius])
    return dict(case,source="synthetic quadratic",reference="unit flux",
                apparent_T=[(current(x)-10)/(current(1)-10) for x in (.13,.57,.88)],knots=knots)


def error(n):
    rows = solve(**trial(n,0))["estimates"]
    return max(abs(r["estimated_T"]-x) for r,x in zip(rows,(.13,.57,.88)))


assert error(128)<error(8)/50
wide = solve(**trial(128,1e-6))
for x,r in zip((.13,.57,.88),wide["estimates"]):
    a,b = r["model_interval"]
    assert a<=x<=b
for key in ("equal_incoherent","unsaturated"):
    assert solve(**dict(case,**{key:False}))["status"]=="unresolved"
assert solve(**dict(case,knots=[[1,-.4,0]]))["status"]=="unresolved"

# With reference flux 0.8 the same half-reference query probes 0.4.
# Whatever the intermediate detector response, equal-aperture additivity
# implies I(0.4)/I(0.8) = .5/(1+sigma(0.8)).
half = dict(case,source="synthetic",reference="unit flux",reference_fraction=.8,
            knots=[[.2,.004,.002],[.4,.008,.003],[.8,.015,0],[1,.022,.004]],
            apparent_T=[.5/1.015])
best = solve(**half)["estimates"][0]
assert all(abs(x-.5)<1e-12 for x in best["model_interval"])
interval = solve(**dict(half,apparent_radius=[.001]))["estimates"][0]["model_interval"]
assert interval[0]<.4995 and interval[1]>.5005
assert abs(solve(**dict(half,reference_fraction=1))["estimates"][0]["estimated_T"]-.5)>.003
print(json.dumps(dict(half_flux=best,with_readout_error=interval)))
