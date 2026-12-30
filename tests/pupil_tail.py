"""Independent tail standard and shared scale, installed example."""
from copy import deepcopy
from fractions import Fraction as F
import json
from subprocess import check_output
import sys
from os_photonics.pupil_standard import solve

example = json.loads(check_output([sys.executable,"-I","-m","os_photonics",
                                   "--python-example","pupil_standard"]))
standard = deepcopy(example["calibration"])
del standard["slope"]
standard.update(source="synthetic red standards",amplitude=[.8,1.4])
for i,row in enumerate(standard["frames"]):
    del row["x"]
    row.update(id="s"+str(i),ratio=.5,T=600000)
    row["dark"]["id"] = "sd"+str(i)

joint = solve(**example,tail_standard=standard)
assert joint["combined_risk"]==.04 and joint["status"]=="above"
gain = F(joint["witness"]["tail_scale"])
a,b = joint["tail_standard"]["joint_scale"]
assert F(str(a))<=gain<=F(str(b)) and a<=1.2<=b and a>1
assert len(joint["witness"]["powers"])==5
assert len(joint["outside_bounds"])==1
exact = solve(**example,tail_standard=dict(standard,amplitude=[1.2,1.2]))
direct = deepcopy(example)
for pair in direct["meter"]["outside"]["responses"].values():
    pair["tail"][0] = .48
fixed = solve(**direct)
for key in ("residual_W","outside_bounds","holdout","guard_holdout","knot_bounds"):
    assert exact[key]==fixed[key]
assert F(exact["witness"]["tail_scale"])==F(6,5)
lo,hi = joint["residual_W"]
assert lo<=fixed["residual_W"][0]<=fixed["residual_W"][1]<=hi
assert solve(**example,tail_standard=dict(standard,independent=False))["status"]=="unresolved"
bad = deepcopy(standard)
bad["frames"][-1]["T"] *= 2
wrong = solve(**example,tail_standard=bad)
assert wrong["status"]=="holdout_mismatch" and not wrong["witness"]
assert wrong["residual_W"]==joint["residual_W"]
for change in (dict(amplitude=[1,3]),dict(kind="measured"),dict(risk=.99)):
    try:
        solve(**example,tail_standard=dict(standard,**change))
    except ValueError:
        continue
    raise AssertionError(change)
print("Fixed, uncertain and inconsistent independent tail standards checked")
start,end = map(F,joint["tail_standard"]["joint_exact"])
assert start<=gain<=end

# Verify projection back to the physical band before angular transfer.
from os_photonics.pupil_radiometry import solve as propagate
data = deepcopy(example)
del data["meter"]["response_W"],data["meter"]["outside"]["lines"]["tail"]["response_W"]
design = dict(source="synthetic interface",target_nm=532,pilot_nm=600,limit=.2,
              stack=dict(substrate_n=1.5),angle_panels=1,
              target=[dict(u=[.11,.12],v=[.01,.02],incident_W=1)])
assessment = dict(calibration_source="synthetic",weight_error=0,chromatic_error=0,
                  shift_u=[0,0],shift_v=[0,0])
def frame(name,count):
    return dict(id=name,pattern=name,count=count,reference_count=1000000,
                signal_dark=dict(count=0,duration_ratio=10),reference_dark=dict(count=0,duration_ratio=10),
                stable_background=True)
pilot = dict(source="synthetic",kind="synthetic",unit_ratio=[.8,1.2],linear_poisson=True,
             simultaneous=True,unsaturated=True,shared_ratio=True,
             frames=[frame("clear",1000000),frame("positive",900000)])
output = propagate(**data,tail_standard=standard,design=design,assessment=assessment,
                   observation=pilot,pilot_risk=.01,common_geometry=True)
assert output["status"]=="above" and output["alpha"]==.05
assert all(len(p)==5 and sum(map(F,p))==1 for p in output["spectrum"]["fit_vertices"])
print("Physical powers and aggregate risk checked after transfer")

# Conditional joint extrema keep fitted predictions intact.
details = solve(**example,tail_standard=standard,joint_extrema=True)
edges = details.pop("joint_at_witness")
assert details==joint
lo,hi = joint["residual_W"]
a,b = [F(row["residual_W"]) for row in edges]
assert F(str(lo))<=a<=b<=F(str(hi))
for row in edges:
    powers = list(map(F,row["powers"]))
    assert len(powers)==5 and sum(powers)==1
    assert start<=F(row["tail_scale"])<=end
    weights = example["meter"]["response_W"]+[.8]
    assert sum(p*F(str(w)) for p,w in zip(powers,weights))==F(row["residual_W"])
assert "joint_at_witness" not in solve(**example,tail_standard=bad,joint_extrema=True)
print("Joint endpoint replay and unchanged fit checked")
