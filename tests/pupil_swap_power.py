"""Rational product box and visibility-clipped boundary tests."""
from fractions import Fraction as F
from os_photonics.pupil_swap_power import _box,solve


def rows(a,b,c,d):
    return [(None,s,(F(l),F(h)),(F(1),F(1)),None) for s,l,h in ((1,a,b),(-1,c,d))]

gain = F(1),F(2)
assert _box(rows(5,6,1,2),gain,F(1)) is None
assert _box(rows(3,4,1,2),gain,F(1,10)) is None
box,points = _box(rows(1,9,F(1,4),2),gain,F(1,3))
assert points[1][0]/points[1][1]==4
assert box==((F(1),F(4)),(F(1,2),F(2)))
for x,y in points:
    assert 1<=x*y<=4

frames = [dict(id=str(i),sign=s,T=t,C=10**6,drift=[1,1],split="fit" if i<2 else "holdout",
               dark=dict(id="d"+str(i),T=0,C=0,duration_ratio=10))
          for i,(s,t) in enumerate([(1,2000000),(-1,500000)]*2)]
case = dict(source="synthetic",kind="synthetic",frames=frames,risk=.01,gain_ratio=[.8,1.2],
            visibility=[1,1],photon_total=[1,1],scale_per_W="1/3",error_W=0,stationary=True,
            symmetric_swap=True,independent_poisson=True,stable_dark=True,simultaneous=True,unsaturated=True)
result = solve(**case)
l,h = result["residual_W"]
assert result["status"]=="above" and l<=1<=h
assert solve(**dict(case,visibility=[.1,.1]))["status"]=="fit_mismatch"
assert solve(**dict(case,symmetric_swap=False))["status"]=="unresolved"
assert solve(**dict(case,frames=[dict(r,T=0) for r in frames]))["status"]=="unresolved"
print("Swap geometry, calibration and positive-net checks passed")

import json
from subprocess import check_output
import sys
from os_photonics.pupil_conditioned import Study

sample = json.loads(check_output([sys.executable,"-I","-m","os_photonics","--python-example","pupil_standard"]))
data = sample["meter"]
del data["response_W"],data["outside"]["lines"]["tail"]["response_W"]
sample["calibration"]["slope"] = [0,0]
fit = Study(**sample)
analyzer = dict(slope=0,curvature=0,response_W=[.3,-.3,.3,-.3,.3],outside_totals=[1],floor=1)
nominal = fit.prepare(**analyzer)
assert nominal["photon_total"]==[1.,1.] and nominal["error_W"]==0
swap = dict(case)
del swap["photon_total"],swap["scale_per_W"]
args = dict(analyzer=analyzer,swap=swap,common_distribution=True,common_response=True)
output = fit.assess(**args)
assert output["combined_risk"]==.04 and output["status"]=="above"
assert fit.assess(**dict(args,common_response=False))["status"]=="unresolved"
# Held standards can exclude the nominal response, without changing
# a fit-only photon bound or differential mismatch.
sample["calibration"]["frames"][-1]["T"] *= 2
wrong = Study(**sample).assess(**args)
assert wrong["transfer"]==output["transfer"] and wrong["status"]=="holdout_mismatch"
print("Conditional photon normalization and held standard checked")

from os_photonics.pupil_common import Study as JointStudy, _ranges
sample["calibration"]["frames"][-1]["T"] //= 2
joint = JointStudy(**sample)
assert joint.joint(**args)["status"]=="common_mismatch"
matched = joint.joint(**dict(args,swap=dict(swap,visibility=[.33,.34])))
assert matched["status"]=="witnessed"
for edge in matched["joint_at_witness"]:
    replay = edge["swap"]
    z = F(replay["contrast"])*F(replay["visibility"])
    assert F(replay["odds_squared"])==((1+z)/(1-z))**2
    assert sum(map(F,edge["powers"]))==1
assert joint.joint(**dict(args,common_response=False))["status"]=="unresolved"
assert _ranges([dict(odds_squared="1")]*2,[F(1)])[1]==(0,0)
assert _ranges([dict(odds_squared="2")]*2,[F(1)])[1] is None
print("Shared spectrum, incompatible swap and exact odds checked")

from os_photonics.pupil_signs import Study as Search
assert Search(**sample).search(**args)["status"]=="common_mismatch"
try:
    import scipy
except ImportError:
    print("Optional calibration search needs SciPy")
else:
    result = Search(**sample).search(**dict(args,swap=dict(swap,visibility=[.33,.34])))
    assert result["status"]=="witnessed" and result["signs"]=="unresolved"
    low,high = result["outer"]["shared"]["residual_W"]
    a,b = [float(F(v)) for v in result["sampled_extrema_W"]]
    assert 0<low<=a<=b<=high
    print("Single calibration witnesses and dual bounds checked")
from os_photonics.pupil_shape import Study as Shape
probe = Shape(**sample)
anchor = probe.fit["witness"]
point = {key:float(F(anchor[key])) for key in ("amplitude","slope","curvature")}
inputs = dict(args,swap=dict(swap,visibility=[.33,.34]),point=point,coefficients=[0,0,0])
tested = probe.probe(**inputs)
assert tested["status"]=="witnessed"
assert tested["joint_at_witness"]==matched["joint_at_witness"]
try:
    probe.probe(**dict(inputs,coefficients=[.01,0,0]))
except ValueError:
    pass
else:
    raise AssertionError("unconstrained standard perturbation")
assert probe.probe(**dict(inputs,point=dict(point,amplitude=9)))["status"]=="point_mismatch"
print("Calibration null and fixed response checked")

from os_photonics.pupil_shape_line import Study as Line
cal = sample["calibration"]
lines = {key:value for key,value in cal.items() if key not in ("slope","amplitude")}
lines["frames"] = [dict(cal["frames"][0],id="L",x=-.5),
                   dict(cal["frames"][-1],id="R",x=.5)]
run = Line(**sample)
options = dict(inputs,coefficients=[0,-1,0,1],scale=[-.04,.04],lines=lines)
assert run.enclose(**dict(options,lines=dict(lines,independent=False)))["status"]=="unresolved"
wrong = dict(lines,frames=[lines["frames"][0],dict(lines["frames"][1],T=400000)])
assert run.enclose(**dict(options,lines=wrong))["status"]=="holdout_mismatch"
if "scipy" in globals():
    result = run.enclose(**options)
    l,h = result["scale"]
    assert -.04<l<0<h<.04
    assert result["status"]=="outer_only" and result["combined_risk"]==.05
    print("Continuous response coefficient and held reference checked")

from os_photonics.pupil_shape_fit import Study as Fitted, _box_vertices
vertices = _box_vertices([(F(-1),F(1))]*4,[((F(1),)*4,F(-3))])
assert len(vertices)==5 and all(sum(v)<=-3 for v in vertices)
assert _box_vertices([(F(0),F(0))]*4,[((F(0),)*4,F(-1))])==[]
if "scipy" in globals():
    options.pop("point")
    fitted = Fitted(**sample).enclose(**options)
    assert fitted["status"]=="outer_only"
    l,h = fitted["lines"]["joint_scale"]
    assert l<0<h
    print("Joint response and reciprocal amplitude bounds checked")
