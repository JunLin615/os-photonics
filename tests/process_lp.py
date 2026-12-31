"""One study-wide LP budget, including blind count forecasts and extrema."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import process_files, archive
from os_photonics.process_lots import solve
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
for lot in study["lots"]:
    del lot["readings"]
study["job"]["layer_radius_nm"] = [0]
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
study.update(calibration_ranges=True,forecast_steps=3,
    forecast_counts=[dict(instrument="M",time_s=2,lot="C",row="witness")],
    shared_instruments=[dict(id="M",source="synthetic",gain_counts=[500,1500],
        dark_counts=[-20,100],drift_counts_s=[-4,4])],
    raw_csv=dict(source="synthetic",text=header+"""zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
a,M,0,A,witness,,280,200
b,M,1,B,witness,,280,200
"""))
blind = solve(**study,plan_only=True,lp_limits=dict(max_solves=100))
usage = blind["lp_usage"]
print(usage)
# Each model gets two feasibility checks, six extrema and two checks per step.
assert usage["solves"]==2*(2+6+6)
limits = {"max_"+k:v for k,v in usage.items()}
bounded = solve(**study,plan_only=True,lp_limits=limits)
baseline = solve(**study,plan_only=True)
for a,b in zip(bounded["models"],baseline["models"]):
    assert a["blind_counts"]==b["blind_counts"]
    assert a["shared_training"]["outer_calibration"]==b["shared_training"]["outer_calibration"]
for key in limits:
    try:
        solve(**study,plan_only=True,lp_limits={key:limits[key]-1})
    except ValueError as exc:
        assert key in str(exc)
    else:
        raise AssertionError(key)
with TemporaryDirectory() as folder:
    job = Path(folder)/"job.json"
    job.write_text(json.dumps(dict(study,lp_limits=limits)))
    more = Path(folder)/"more.json"
    more.write_text(json.dumps(dict(holdout=dict(source="test",text=header+"c,M,2,C,witness,,380,10\n"))))
    plan = Path(folder)/"plan.zip"
    process_files.write(plan,[("test",job)],source="synthetic")
    assert archive.read(plan,"test")["result"]==bounded
    row, = process_files.write(Path(folder)/"result.zip",[("test",more)],previous=plan,
                               source="synthetic")["entries"]
    print(row)
    assert not row["ok"] and "LP" in row["error"]

# A small tableau whose elimination creates wider denominators.
from os_photonics.process_drift import _feasible, LPBudget
from fractions import Fraction
budget = LPBudget({"max_bits":8})
constraints = [({0:-7},-1),({0:1,1:-5},0)]
assert _feasible(2,constraints,lp=budget)==[Fraction(1,7),Fraction(1,35)]
assert budget.used["bits"]==6
assert budget.used["table_bytes"]==64*3+16+6*112
for limits in (dict(max_bits=5),dict(max_table_bytes=879)):
    try:
        _feasible(2,constraints,lp=LPBudget(limits))
    except ValueError as exc:
        assert next(iter(limits)) in str(exc)
    else:
        raise AssertionError(limits)

# Same dense tableau, different sparse and objective work. A zero stored
# explicitly still needs a mapping slot. Objective width is separate.
def charge(rows,objective=None):
    limit = LPBudget(dict(max_solves=1))
    _feasible(2,rows,objective,lp=limit)
    return limit.used
light = charge([({0:1},1)])
full = charge([({0:1,1:0},1)],{0:1})
wide = charge([({0:1,1:0},1)],{0:2**120})
assert [x["sparse_entries"] for x in (light,full,wide)]==[2,4,4]
assert light["table_bytes"]==full["table_bytes"]==wide["table_bytes"]
assert light["workspace_bytes"]<full["workspace_bytes"]<wide["workspace_bytes"]
