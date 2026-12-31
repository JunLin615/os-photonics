"""Synthetic raw detector plus continuous film, with rational polygon checks."""
from fractions import Fraction as F
from itertools import combinations
from math import isclose
from os_photonics import solve
from os_photonics.study import record, replay


def extremes(strips, gain):
    # Independent intersections of every pair of boundary lines in (gain,dark).
    planes = [(1, 0, F(gain[1])), (-1, 0, -F(gain[0]))]
    for (l, h), (a, b) in strips:
        planes.extend([(F(l), 1, F(b)), (-F(h), -1, -F(a))])
    vertices = []
    for (a,b,c), (d,e,f) in combinations(planes, 2):
        det = F(a*e-b*d)
        if det:
            g, dark = (c*e-f*b)/det, (a*f-d*c)/det
            if all(x*g+y*dark <= z for x,y,z in planes):
                vertices.append(g)
    return (min(vertices), max(vertices)) if vertices else None


job = solve(dict(task="guide", model="processcover"))["example"]
fit, target, probe = job["rows"]
meter = dict(id="ccd", source="synthetic dark and unity", dark_counts=[0,50],
             gain_counts=[500,2000], references=[dict(power=p,counts=c,error_counts=1)
                                                 for p,c in [(0,20),(1,1020)]])
job["instruments"] = [meter]
del fit["value"], fit["abs_error"]
fit.update(instrument="ccd", counts=20, error_counts=2)
verify = dict(fit, id="new400", device="plate", role="verify", samples=probe["samples"],
              counts=380, error_counts=10)
job["rows"].extend([verify,dict(verify,id="held",role="holdout",counts=20)])
saved = record(job, source="synthetic raw")
assert replay(saved, atol=0, rtol=0)["matches"]
out = saved["result"]
assert out["initial"]["pass_count"] == [0,1]
assert out["initial"]["holdouts"][0]["overlap"]
assert out["conditioned"]["decision"] == "pass"
assert not out["conditioned"]["holdouts"][0]["overlap"]
for box in out["boxes"]:
    strips = [([0,0],[0,50]),([0,0],[19,21]),([1,1],[1019,1021])]
    for key, i, span in [("calibration",0,[18,22]),("joint_calibration",3,[370,390])]:
        strips.append((box["ranges"][i],span))
        exact = extremes(strips, meter["gain_counts"])
        if not exact:
            assert box[key] is None
            continue
        result, = box[key]
        assert all(isclose(float(x),y,abs_tol=1e-10) for x,y in zip(exact,result["gain_range"]))
        w = result["witness"]
        if w:
            for power, (lo,hi) in strips:
                assert all(lo <= w["dark_counts"] + w["gain_counts"]*p <= hi for p in power)
print(out["initial"],out["conditioned"])

# A different offset can explain each row separately, even on the same film.
# Sharing one instrument forbids those incompatible explanations.
job.update(layer_radius_nm=[0], rows=[fit,target])
meter.update(dark_counts=[0,100],gain_counts=[1000,1000],
             references=[dict(power=0,counts=50,error_counts=50)])
fit.update(counts=380)
other = dict(fit, id="second",counts=440,role="verify")
job["rows"].append(other)
joint = solve(job)["result"]
assert joint["initial"]["status"] == "feasible"
assert joint["conditioned"]["status"] == "excluded"
job["instruments"].append(dict(meter,id="separate"))
other.update(instrument="separate")
assert solve(job)["result"]["conditioned"]["status"] == "feasible"
