"""Choose one post-growth reading to constrain the in-use response."""
import json
from math import sin,pi
import subprocess
import sys

from os_photonics import solve

model = solve(dict(task="examples"))["dwellcover"]
model["trial_nm"] = [53,55,58,60,62,64,66]
model["observations"] = [o for o in model["observations"] if o["split"]=="fit"]
candidates = []
for w in [400,480,600,780,950,532]:
    oblique = w==532
    sample = dict(angle_deg=45 if oblique else 0,wavelength_nm=w,polarization="s",weight=1)
    model["observations"].append(dict(split="probe",id=f"r{w}",samples=[sample],quantity="R"))
    if not oblique:
        f = sin(4*pi*60/w)**2
        candidates.append(dict(id=f"r{w}",source="synthetic absolute bounds",
                               abs_error=.002,reading=9*f/(16+9*f)))
request = dict(model=model,target="r532",candidates=candidates,limit=.007)
result = json.loads(subprocess.check_output(
    [sys.executable,"-m","os_photonics.dwell_plan"],input=json.dumps(request),text=True))
assert [s["status"] for s in result["scores"]]==["insufficient"]*2+["sufficient"]*3
# Independent oblique s reflection at the actual endpoint.
q = (4-.5)**.5
y = .5**.5
a = ((q/y-y/q)*sin(2*pi*60*q/532)/2)**2
truth = a/(1+a)
for row in result["scores"]:
    l,h = row["conditional_range"]
    assert l<=truth<=h and h-l<=row["width"][1]+1e-12
print(json.dumps(dict(request=request,result=result)))
