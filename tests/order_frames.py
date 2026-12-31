"""Replay balanced phase frames with one calibrated detector and no optical rerun."""
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as process
import math
import json

case = run_path(str(Path(__file__).with_name("order_focus.py")))
archive = case["archive"]
original = json.dumps(archive,allow_nan=False)
csv = """wavelength_nm,power_W,power_error_W,current_A,current_error_A
600,0,0,1e-10,0
600,1e-6,0,5.001e-7,0
"""
channel = dict(standards_csv=csv,limit_A=1e-6,window_A=[0,1e-6],tolerance_A=1e-12)
contrast = dict(coefficients=dict(plus=1,minus=-1),window_A=[-1e-6,1e-6],tolerance_A=1e-12)
for phase in (0,math.pi/2,math.pi):
    ref = dict(wavelength_nm=600,reference_sqrt_W=[1e-4,0],phase_rad=phase)
    frames = {k:dict(output=k,objective="reflection",references=[ref]) for k in ("plus","minus")}
    out = process.photocurrent(archive,source="synthetic LO",kind="synthetic",frames=frames,
                              channels={k:channel for k in frames},contrasts=dict(D=contrast))
    assert out["accepted"]==["spot"]
    row = out["designs"]["spot"]["scenarios"]["nominal"]
    ranges = row["contrasts"]["D"]["current_ranges_A"]
    print(phase,ranges)
    for j,level in enumerate(case["r"]["levels"]):
        mode = level["finite"]["beam"]["receivers"][0]
        x,y = mode["signal_sqrt_W"]
        expected = 1e-4*(math.cos(phase)*x+math.sin(phase)*y)
        assert all(math.isclose(v,expected,rel_tol=1e-10) for v in ranges[j])
        if phase==0:
            assert math.isclose(expected,mode["frames"][0]["balanced_W"]/2)
assert json.dumps(archive,allow_nan=False)==original
