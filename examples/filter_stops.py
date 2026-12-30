"""Historical published measurements with hypothetical rounding budgets."""
import json
from os_photonics.paired import solve

# K. D. Mielenz, J. Res. NBS 76A (1972), Table 2. Transcription of
# dimensionless apparent transmittances only. See docs/paired.md.
pairs = [(.10399,.10303),(.31362,.31211),(.58981,.58588)]


def replay(radius):
    rows = [dict(id=str(i+1),A=x,B=y,error_A=radius,error_B=radius,
                 split="fit" if i<2 else "holdout") for i,(x,y) in enumerate(pairs)]
    case = dict(kind="published",source="https://doi.org/10.6028/jres.076A.040 Table 2",
                configuration_a="f/5 limiting lens 1",configuration_b="f/5 limiting lens 2",
                budget_source=f"assumed absolute half width {radius} per printed reading",
                rows=rows,gain_range=[0,2],offset_range=[-1,1])
    return solve(**case), solve(**dict(case,offset_range=[0,0]))


exact,gain_only = replay(0)
(x,y),(u,v),(w,t) = pairs
prediction = y+(v-y)*(w-x)/(u-x)
assert gain_only["status"]=="excluded"
assert abs(exact["holdout"][0]["predicted_B"][0]-prediction)<1e-12
assert abs(prediction-t-.001695368506416)<1e-12
rounded,gain_only = replay(.000005)
assert gain_only["status"]=="excluded"
# Independent extremum over all five printed inputs. The held-out
# ordinate is kept separate, so its uncertainty only enters the gap.
from itertools import product
corners = []
for signs in product((-1,1),repeat=5):
    a,b,c,d,e = [p+s*.000005 for p,s in zip((x,y,u,v,w),signs)]
    corners.append(b+(d-b)*(e-a)/(c-a))
l,h = rounded["holdout"][0]["predicted_B"]
assert abs(min(corners)-l)<1e-12 and abs(max(corners)-h)<1e-12
assert .0016 < rounded["holdout"][0]["gap"] < .0017
wide,_ = replay(.0005)
assert wide["holdout"][0]["status"]=="overlap"
print(json.dumps(dict(rounded=rounded,wide=wide)))

# Synthetic reference. Independent slope sweep checks the envelope extrema
# and the impact of keeping slope and offset correlated.
trial = dict(kind="synthetic",source="control",configuration_a="A",configuration_b="B",
             budget_source="synthetic",gain_range=[0,2],offset_range=[-.25,.25])
rows = [dict(id=str(i),A=x,B=y,error_A=0,error_B=.05,split="fit")
        for i,(x,y) in enumerate([(.2,.3),(.5,.5),(.8,.7)])]
rows.append(dict(id="test",A=.6,B=.5,error_A=.02,error_B=0,split="holdout"))
out = solve(**trial,rows=rows)
lower,upper = [],[]
for j in range(20001):
    g = j/10000
    a = max([-.25]+[r["B"]-.05-g*r["A"] for r in rows[:-1]])
    b = min([.25]+[r["B"]+.05-g*r["A"] for r in rows[:-1]])
    if a<=b:
        lower.append(.58*g+a)
        upper.append(.62*g+b)
l,h = out["holdout"][0]["predicted_B"]
assert abs(min(lower)-l)<1e-4 and abs(max(upper)-h)<1e-4
rows[-1]["B"] = .95
assert solve(**trial,rows=rows)["holdout"][0]["predicted_B"] == [l,h]

assert abs(rounded["joint_holdout"]["extra_B"]-rounded["holdout"][0]["gap"])<1e-13
assert wide["joint_holdout"]["status"]=="compatible"

# A fit anchor at the midpoint forces the sum of endpoint predictions
# to equal 1. The two observations sum to 1.25, hence slack >= .125.
def point(key,x,y,split="holdout"):
    return dict(id=key,A=x,B=y,error_A=0,error_B=0,split=split)


anchor = point("center",.5,.5,"fit")
ends = [point("left",.25,.375),point("right",.75,.875)]
check = solve(**trial,rows=[anchor,*ends])
assert all(row["status"]=="overlap" for row in check["holdout"])
joint = check["joint_holdout"]
assert joint["status"]=="excluded" and joint["extra_B"]==.125
assert joint["witness"]==dict(gain=1.,offset=0.)
assert check["gain"]==[.5,1.5] and check["offset"]==[-.25,.25]
print("Joint holdout",joint)
# Both test rows share x. Increasing each half-width by half their
# discrepancy allows them to touch at B=.3.
tie = solve(**trial,rows=[anchor,point("one",.25,.2),point("two",.25,.4)])
assert tie["joint_holdout"]["extra_B"]==.1
passive = solve(**trial,rows=[point("a",.2,.4,"fit"),point("b",.4,.8,"fit"),
                              point("c",.9,1.)])
assert passive["joint_holdout"]==dict(status="no_passive_prediction",extra_B=None)

# With one held-out row, the published signed residual interval follows
# by subtracting the frozen prediction interval from the reading interval.
record = rounded["holdout"][0]
p0,p1 = record["predicted_B"]
o0,o1 = record["observed_B"]
drift = rounded["joint_holdout"]["common_B_drift"]
assert abs(drift["range"][0]-(o0-p1))<1e-14
assert abs(drift["range"][1]-(o1-p0))<1e-14
assert abs(drift["nearest_zero"]+record["gap"])<1e-14
assert wide["joint_holdout"]["common_B_drift"]["nearest_zero"]==0.
assert joint["common_B_drift"]==dict(range=[.125,.125],nearest_zero=.125,
                                      witness=dict(gain=1.,offset=0.))
assert tie["joint_holdout"]["common_B_drift"] is None
# A drift cannot put the corrected held-out reading outside [0,1].
bounded = solve(**trial,rows=[anchor,point("end",1.,.1)])
d = bounded["joint_holdout"]["common_B_drift"]
assert d["range"]==[-.9,-.65]
print("Signed readout drift",drift)
