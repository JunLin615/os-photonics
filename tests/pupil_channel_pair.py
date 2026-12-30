"""Installed paired calibration and same-totals stationarity controls."""
from copy import deepcopy
import json
from subprocess import check_output
import sys

from os_photonics.pupil_channel_pair import solve
from os_photonics.pupil_moment_channel import solve as read
from os_photonics.utilities import guide


case = guide("pupil_channel_pair")["example"]
raw = check_output([sys.executable,"-I","-m","os_photonics","--python-example","pupil_channel_pair"])
assert json.loads(raw)==case
result = solve(**case)
assert json.loads(check_output([sys.executable,"-I","-m","os_photonics.pupil_channel_pair"],input=raw))==result
assert result["status"]=="outer_only"
lo,hi = result["science"]["power_W"]
assert -77e-6<lo<-76e-6 and 29e-6<hi<30e-6
assert solve(**dict(case,stable_transfer=False))["status"]=="unresolved"
print("Installed example, original unresolved sign and missing transfer evidence checked")

for mutation in ("dark","bright","id","state","scale","kind","model","cap","copy","risk"):
    args = deepcopy(case)
    cal,obs = args["calibration"],args["science"]
    if mutation=="dark":
        obs["frames"][0]["dark"]["id"] = cal["frames"][0]["id"]
    elif mutation=="bright":
        obs["frames"][0]["id"] = cal["frames"][0]["dark"]["id"]
    elif mutation=="id":
        obs["response"]["id"] += "-new"
    elif mutation=="state":
        obs["response"]["states"].reverse()
    elif mutation=="scale":
        obs["response"]["scale_nm"] += 1
    elif mutation=="kind":
        obs["kind"] = "measured"
    elif mutation=="model":
        obs["model"]["nominal_W"][0] = 0
    elif mutation=="cap":
        cal["maximum"] = .01
    elif mutation=="copy":
        obs["contrast_error"] = 0
    else:
        args["risk"] = .01
    try:
        solve(**args)
    except ValueError:
        continue
    raise AssertionError(mutation)
print("Duplicate IDs, mismatched data and calibration bypasses rejected")

bad = deepcopy(case)
bad["calibration"].update(peak_error=0)
assert solve(**bad)["status"]=="calibration_slope_mismatch"
# Opposite channel transfers leave each bright total and both pooled ports fixed.
bad = deepcopy(case)
for r,delta in zip(bad["science"]["frames"],(10**9,-10**9)):
    r["T"] += delta
    r["C"] -= delta
legacy = dict(bad["science"])
del legacy["response"]
pooled = read(**legacy,contrast_error=result["calibration"]["contrast_error"])
assert pooled==result["science"]
conflict = solve(**bad)
assert conflict["status"]=="frame_contrast_mismatch" and "science" not in conflict
print("Peak conflict and same-totals frame contradiction checked")
