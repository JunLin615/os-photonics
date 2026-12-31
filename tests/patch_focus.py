"""Synthetic glass focus with two independent coherent receivers."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from os_photonics import solve
from os_photonics.cubepolar import build, read_focus

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
receive = dict(source="synthetic",reference_sqrt_W=[1e-4,2e-5],phase_rad=[0,1])
lower = dict(na=1.4,inner_na=.8,analyzer=[1,0,0],receive=receive)
upper = dict(na=.95,side="upper",analyzer=[0,1,0],receive=receive)
support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil,collections=[lower,upper])
case = dict(task="array_patch",source="synthetic",periods=[2,1],indices=[["film"]],pixel_nm=30,
            materials=dict(film=dict(source="synthetic",samples=[[500,1.5,.03],[600,1.4,.04]])),
            support=support)
jones = [[.6,0],[0,.8]]
exposures = [dict(weight=p,wavelength_nm=w,ensemble=[[1,*jones]]) for p,w in [( .3,532),(.5,550),(.1,561),(.1,620)]]
packet = build(case,wavelengths_nm=[532,550,620])
assert packet["channel_wavelengths_nm"] == [[532,550],[532,550]],packet
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"packet.json"
    path.write_text(json.dumps(packet,allow_nan=False))
    reader = Path(__file__).resolve().parents[1]/"os_photonics"/"cubepolar.py"
    reply = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path)],
                       input=json.dumps(dict(exposures=exposures)),text=True))
assert reply == read_focus(packet,exposures)
assert reply["status"]=="partial" and reply["flux"]["missing_weight"]==.2
assert [r["status"] for r in reply["rows"]]==["computed","computed","outside_domain","error"]
for row in reply["rows"][:2]:
    result = solve(dict(case,wavelength_nm=row["wavelength_nm"],operation="finite",
                        support=dict(support,polarization=jones)))["result"]["finite"]
    for k in ("reflected_W","transmitted_W","absorbed_W","reflected_cross_W","transmitted_cross_W"):
        assert abs(row[k]-result["beam"][k])<1e-15
    for channel,port in zip(row["channels"],result["beam"]["receivers"]):
        for k in ("signal_W","scattered_W","empty_W","interference_W","change_W"):
            assert abs(channel[k]-port[k])<1e-15
        for f,g in zip(channel["frames"],port["frames"]):
            for k in ("plus_W","minus_W","balanced_W"):
                assert abs(f[k]-g[k])<1e-15
print(reply["flux"])
bad = build(dict(case,support=dict(support,collections=[lower,dict(upper,na=1.1)])),wavelengths_nm=[532])
mixed = read_focus(bad,[dict(weight=1,wavelength_nm=532,ensemble=[[.5,*jones],[.5,[-.6,0],[0,-.8]]])])
assert mixed["status"]=="partial" and mixed["flux"]["status"]=="computed"
a,b = mixed["channels"]
assert a["status"]=="computed" and b["status"]=="unavailable"
assert a["covered_contribution"]["frames"][0]["balanced_W"]==0
assert a["covered_contribution"]["signal_W"]>0

# Power changes the incident and scattered amplitudes but leaves the
# external reference fixed, including a dark dwell and an unmodeled line.
variable = [dict(exposures[0],power_W=.004,weight=.25),
            dict(exposures[1],power_W=0,weight=.5),
            dict(exposures[2],power_W=.002,weight=.25)]
scaled = read_focus(packet,variable)
independent = solve(dict(case,wavelength_nm=532,operation="finite",
                         support=dict(support,polarization=jones,glass_pupil=dict(pupil,power_W=.004))))["result"]["finite"]
assert scaled["flux"]["covered_input_W"]==.001 and scaled["flux"]["missing_input_W"]==.0005
assert abs(scaled["device"]["ledger"]["absorption_W"]-.25*independent["absorption_W"])<1e-16
for i,channel in enumerate(scaled["channels"]):
    assert channel["covered_input_W"]==.001 and channel["missing_weight"]==.25
    mode = independent["beam"]["receivers"][i]
    for k in ("empty_W","interference_W","signal_W","scattered_W"):
        assert abs(channel["covered_contribution"][k]-.25*mode[k])<1e-16
    dark = abs(complex(*receive["reference_sqrt_W"]))**2/2
    for f,g in zip(channel["covered_contribution"]["frames"],mode["frames"]):
        assert abs(f["balanced_W"]-.25*g["balanced_W"])<1e-16
        for k in ("plus_W","minus_W"):
            assert abs(f[k]-.25*g[k]-.5*dark)<1e-16
