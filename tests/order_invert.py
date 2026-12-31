"""Recover frequency-coded complex signals with independent withheld frames."""
import cmath
import json
import math
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as process

signals = [1e-4-2e-5j,-3e-5+5e-5j]
waves = [450,900]
response = [dict(wavelength_nm=w,A_per_W=g) for w,g in zip(waves,[.3,.6])]
frames = {}
observations = {}
for j in range(10):
    phase = math.tau*j/9
    refs = [dict(wavelength_nm=w,reference_sqrt_W=[1e-4,-2e-5],phase_rad=phase*(k+1))
            for k,w in enumerate(waves)]
    sign = -1 if j%2 else 1
    frames[str(j)] = dict(objective="mode",output="minus" if sign<0 else "plus",references=refs)
    current = 3e-10+sum(g*abs(s+sign*(1e-4-2e-5j)*cmath.exp(1j*ref["phase_rad"]))**2/2
                       for g,s,ref in zip([.3,.6],signals,refs))
    error = (j+1)*1e-13
    observations[str(j)] = dict(current_A=current+sign*error*.75,error_A=error,holdout=j>7)
job = dict(frames=frames,observations=observations,response=response,limit_A=1e-6,
           source="synthetic phase scan",kind="synthetic")
out = process.invert_frames(**job)
json.dumps(out,allow_nan=False)
assert out["rank"]==5
for s,item in zip(signals,out["signals"]):
    for x,y,e in zip((s.real,s.imag),item["signal_sqrt_W"],item["component_error_sqrt_W"]):
        assert abs(x-y)<=e<1e-7
assert all(abs(v["residual_A"])<=v["residual_error_A"] for v in out["comparisons"].values())
print(out["signals"])
observations["9"]["current_A"] += 1e-9
changed = process.invert_frames(**job)
assert changed["signals"]==out["signals"]
held = changed["comparisons"]["9"]
assert abs(held["residual_A"])>held["residual_error_A"]
observations["9"]["current_A"] = 1e-6
assert process.invert_frames(**job)["comparisons"]["9"]["reason"]=="possible_overload"
observations["9"]["holdout"] = False
assert process.invert_frames(**job)["reason"]=="possible_overload"
observations["9"]["holdout"] = True
for spec in frames.values():
    for ref in spec["references"]:
        ref["phase_rad"] = 0
assert process.invert_frames(**job)["reason"]=="rank_deficient"

# Use actual forward currents of a finite focused array at both pitches.
case = run_path(str(Path(__file__).with_name("order_focus.py")))
frames = {str(j):dict(objective="reflection",output="plus",references=[
    dict(wavelength_nm=600,reference_sqrt_W=[1e-4,0],phase_rad=j*math.pi/2)]) for j in range(4)}
forward = process.photocurrent(case["archive"],frames=frames,source="synthetic",kind="synthetic",
                               channels={k:case["channel"] for k in frames})
channels = forward["designs"]["spot"]["scenarios"]["nominal"]["channels"]
for i,level in enumerate(case["r"]["levels"]):
    readings = {k:dict(current_A=v["current_A"][i],error_A=1e-13) for k,v in channels.items()}
    result = process.invert_frames(**dict(job,frames=frames,observations=readings,response=case["channel"]["response"]))
    expected = level["finite"]["beam"]["receivers"][0]["signal_sqrt_W"]
    actual = result["signals"][0]["signal_sqrt_W"]
    print(i,expected,actual)
    assert all(math.isclose(a,b,rel_tol=1e-11) for a,b in zip(expected,actual))
