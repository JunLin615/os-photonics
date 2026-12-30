"""One new acquisition without nominal selection, #7 comment 8225034615."""
import argparse
import json
from pathlib import Path
import numpy as np
from os_photonics.pupil_followup import decide,plan
from pupil_decision import draw,forecast,means,verify


parser = argparse.ArgumentParser()
parser.add_argument("report",type=Path)
parser.add_argument("--above",action="store_true",help="post-hoc one-sided design, #7 comment 8225097708")
args = parser.parse_args()
report = json.loads(args.report.read_text())
result = report["result"]
outside = report["request"]["spectrometer"]["frames"][0]["outside_nm"]
variants,settings = forecast(result["spectrum"],outside,nominal=False)
study = plan(result=result,candidates=variants,risk=.01,goal="above" if args.above else "both")
print(study["selected"],flush=True)
for side,name in enumerate(("nonpositive","nonnegative")):
    verify(result,variants,[dict(adverse_share=r[name]) for r in study["trials"]],side)
if not study["selected"]:
    print("No command. Sign target failed. No draw.")
    print(max(study["trials"],key=lambda r:r["score"]))
    print(study["trials"][9])
if study["selected"]:
    setting = study["selected"]["id"]
    curve,axis = settings[setting]
    t,c = means(curve,axis)
    exposure = draw(np.random.default_rng(7517 if args.above else 7512),"fresh",t,c)
    request = dict(design=study,setting=setting,exposure=exposure,same_distribution=True,
                   independent_poisson=True,simultaneous=True,unsaturated=True,
                   stable_dark=True,calibration_valid=True,fresh=True)
    answer = decide(**request)
    print(curve,axis,exposure,answer)
    print("Sign target",answer["status"]=="above")
    assert decide(**dict(request,calibration_valid=False))["status"]=="unresolved"
    assert decide(**dict(request,exposure=dict(exposure,T=100000000)))["status"]=="incompatible"
    zero = dict(exposure,T=0,C=0,dark=dict(exposure["dark"],T=0,C=0))
    assert decide(**dict(request,exposure=zero))["status"]=="unresolved"
