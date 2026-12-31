"""External reference at a changed grid, resume in JSON and recover from a gap."""
import json
import runpy
from pathlib import Path
import numpy as np
from os_photonics.port_metric import track, checkpoint

data = runpy.run_path(str(Path(__file__).with_name("port_cells.py")))
sample,args,a = [data[k] for k in ("sample","args","a")]
anchor = dict(source="independent synthetic reference",frequency_Hz="1",faces=data["base"]["faces"])
def wave(f):
    return sample(f,[0,2,3,4],[0,.3,2],np.exp(1j*f*.63))
rows = [wave(i) for i in range(1,6)]
whole = track(samples=rows,anchor=anchor,**args)
assert whole["solved"]==5
for row in whole["samples"]:
    np.testing.assert_allclose(row["S"],[[[.4,0]]],atol=1e-14)
fresh = track(samples=rows[:2],anchor=anchor,**args)
state = json.loads(json.dumps(checkpoint(fresh)))
later = track(samples=rows[2:],resume=state,**args)
assert later["origin_Hz"]=="1" and later["anchor_source"]==anchor["source"]
for x,y in zip(whole["samples"][2:],later["samples"]):
    for name in ("S","incident_to_power","outgoing_to_power"):
        np.testing.assert_allclose(x[name],y[name],atol=1e-14)
with np.testing.assert_raises(ValueError):
    track(samples=rows,resume=state,**args)
with np.testing.assert_raises(ValueError):
    track(samples=rows[2:],resume=state,**dict(args,impedance_ohm=50))
bad = track(samples=[dict(a,frequency_Hz="3"),rows[3]],resume=state,**args)
assert [r["status"] for r in bad["samples"]]==["tracking_mismatch","tracking_gap"]
with np.testing.assert_raises(ValueError):
    checkpoint(bad)
restart = track(samples=rows[3:],anchor=dict(anchor,frequency_Hz="4"),**args)
assert restart["solved"]==2 and restart["origin_Hz"]=="4"
print(later["resumed_after_Hz"],restart["samples"][0]["S"])
