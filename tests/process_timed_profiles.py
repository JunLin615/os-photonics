"""Synthetic quarter-wave / half-wave line scans with drifting mixture."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import process_files,process_lots,archive
from os_photonics.utilities import guide


def scan(w):
    return dict(kind="synthetic",source="synthetic scan",
                text=f"profile,wavelength_nm,weight,relative_response\nr,{w},1,\n")


study = guide("process_lots")["example"]
study["models"] = study["models"][1:]
study["job"]["layer_radius_nm"] = [0]
study["lots"].pop(1)
for lot in study["lots"]:
    del lot["readings"]
study["job"]["rows"][0].update(profile="r",samples=[dict(weight=1,polarization="s",angle_deg=0)])
q = dict(instrument="M",time_s=4,lot="C",row="witness")
study.update(calibration_ranges=True,process_regions=True,forecast_steps=12,forecast_counts=[q,dict(q,time_s=11)],
             shared_instruments=[dict(id="M",source="synthetic",gain_counts=[900,1100],
                                     dark_counts=[0,20],drift_counts_s=[-10,10])])
# Reference reads force dark(t)=10+2t, gain=1000. Air/2/air at
# 600 and 300 nm gives R=.36 and 0. Weights .2 -> .8 -> .4.
header = "acquisition,instrument,time_s,lot,row,power,counts,error_counts\n"
raw = study["raw_csv"] = dict(source="synthetic",profile_mix=dict(a=scan(600),b=scan(300)),
    replicates="joint",text=header+"""zero,M,0,,,0,10,0
open,M,0,,,1,1010,0
end,M,10,,,0,30,0
a0,M,0,A,witness,,82,.1
a5,M,5,A,witness,,308,.1
a10,M,10,A,witness,,174,.1
""")
assert process_lots.solve(**study,plan_only=True)["retained"]==[]
raw["profile_times_s"] = [0,5,10]
with TemporaryDirectory() as work:
    folder = Path(work)
    job = folder/"job.json"
    job.write_text(json.dumps(study))
    plan = folder/"plan.zip"
    process_files.write(plan,[("timed",job)],source="synthetic")
    first = archive.read(plan,"timed")["result"]["models"][0]
    predicted,missing = first["blind_counts"]
    print(predicted,missing)
    lo,hi = predicted["counts"]
    assert lo<=262.8<=hi and hi-lo<.5 and missing["reason"]=="outside_profile_times_s"
    held = dict(source="synthetic",text=header+"c,M,4,C,witness,,262.8,.1\n")
    job.write_text(json.dumps(dict(holdout=held)))
    done = folder/"done.zip"
    process_files.write(done,[("timed",job)],source="synthetic",previous=plan)
    result = archive.read(done,"timed")["result"]
    assert result["status"]=="feasible" and result["models"][0]["blind_counts"]==first["blind_counts"]
    joint = result["models"][0]["shared_joint"]
    print(joint["outer_profile_weights"])
    for knot,w in zip(joint["outer_profile_weights"],[.2,.8,.4],strict=True):
        a,b = knot["weights"]["a"]
        assert a<=w<=b and b-a<.00056
    checks = [dict(q,time_s=t) for t in (5,7.5,10,11)]
    out = process_files.remeasure(done,"timed",checks,windows=[[308,308],None,[174,174],None],
                                  max_product_splits=1,lp_limits=dict(max_solves=10))
    assert out["product_usage"]["splits"]<=1
    assert out["conditioning"]["profile_times_s"]==[0,5,10]
    # The midpoint shares both knot powers, including their optical uncertainty.
    assert out["predictions"][1]["counts"]==[241,241]
    assert out["predictions"][3]["reason"]=="outside_profile_times_s"

# Calibration row fixes both mixtures to pure a. A second row has wide
# optical uncertainty, but the same response at both knots. No repeat at
# t=1 is needed to predict its calibrated count there.
from os_photonics.process_drift import ProfileMix,remeasure
meters = [dict(id="M",gain_counts=[1000]*2,dark_counts=[0,0],references=[])]
def read(t,c):
    return dict(instrument="M",time_s=t,counts=c,error_counts=0)
lots = [dict(id="C",readings=dict(cal=read(0,1000),witness=read(0,250)))]
repeat = {("C","cal"):[read(1,1000)]}
region = dict(lots=dict(C=dict(profile_fractions=dict(
    cal=dict(a=[1,1],b=[0,0]),witness=dict(a=[0,1],b=[0,1])))))
args = meters,lots,repeat,[],region,[dict(q,time_s=1)],ProfileMix(["a","b"],[0,1]),None
prediction, = remeasure(*args)
print(prediction)
assert prediction["counts"]==[250,250]
assert remeasure(*args,windows=[[251,251]]) is None
repeat["C","cal"] = [read(1,0)]
assert remeasure(*args)[0]["counts"]==[0,1000]

# Calibrator fixes a=b=1/2 at both times. A dark b channel and a zero
# first witness force a static zero, but the unsplit LP permits 500.
lots[0]["readings"].update(cal=read(0,500),witness=read(0,0))
repeat["C","cal"] = [read(1,500)]
region["lots"]["C"]["profile_fractions"]["witness"]["b"] = [0,0]
assert remeasure(*args)[0]["counts"]==[0,500]
for steps in (1,3):
    usage = dict(limit=steps,splits=0,relaxed_extrema=0)
    band = remeasure(*args,product_usage=usage)[0]["counts"]
    print(usage,band)
    assert band==[0,500/2**steps] and usage["relaxed_extrema"]==1
usage = dict(limit=1,splits=0,relaxed_extrema=0)
assert remeasure(*args,windows=[[400,400]],product_usage=usage) is None

# Exclude the same conflicting reading while building the posterior.
from os_photonics.process_drift import assess
repeat["C","witness"] = [read(1,400)]
meters[0].update(source="synthetic",drift_counts_s=[0,0],
                 references=[dict(time_s=0,power=1,counts=1000,error_counts=0)])
box = dict(box=[[0,1]],inside=True,ranges=[[0,1],[0,1]],
           profiles=dict(a=[[1,1],[0,1]],b=[[0,0],[0,0]]))
records = [(dict(lots[0],role="fit"),dict(boxes=[box],row_ids=["cal","witness"]))]
kwargs = dict(repeats=repeat,mixture=args[6],regions=True)
assert assess(meters,records,1,**kwargs)["status"]=="possible"
refined = assess(meters,records,1,**kwargs,max_product_splits=1)
print(refined)
assert refined["status"]=="excluded" and refined["product_usage"]["splits"]==1

# A single uncertain static a-response x has w0*x=0 and w1*x=.4.
# Thus x>=.4 and the withheld pure-a probe must see w0=0. The
# unsplit relaxation allows w0=.6. Two splits remove x<.25.
from os_photonics.process_drift import forecast
train = [(dict(id="A",role="fit",readings=dict(witness=read(0,0))),records[0][1])]
held = [dict(id="C",blind_fractions=dict(witness=[0,1]),
             profile_fractions=dict(witness=dict(a=[1,1],b=[0,0])))]
params = meters,train,{("A","witness"):[read(1,400)]},held,[dict(q,time_s=0)],12
wide, = forecast(*params,mixture=args[6])
usage = dict(limit=2,splits=0,relaxed_extrema=0)
tight, = forecast(*params,mixture=args[6],product_usage=usage)
print(wide,tight,usage)
assert wide["counts"][1]>=600 and tight["counts"]==[0,0] and usage["splits"]==2

study.update(max_product_splits=2,count_options=[dict(q,id="probe",cost=1,error_counts=1)],count_budget=1)
model = process_lots.solve(**study,plan_only=True)["models"][0]
assert model["option_counts_product_usage"]["limit"]==model["blind_counts_product_usage"]["limit"]==2
assert model["option_counts"][0]==model["blind_counts"][0]
a,b = model["blind_counts"][0]["counts"]
assert a<=262.8<=b and b-a<.5
