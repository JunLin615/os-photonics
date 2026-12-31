"""Common phase acceptance includes interior extrema and correlated cancellation."""
from pathlib import Path
from runpy import run_path
from os_photonics import order_process as process
import math

case = run_path(str(Path(__file__).with_name("order_frames.py")))
frames = case["frames"]
frames["plus"]["references"][0]["phase_rad"] = 0
assert frames["minus"]["references"][0]["phase_rad"]==0
contrast = case["contrast"]
def read(half):
    result = process.photocurrent(case["archive"],source="synthetic phase drift",kind="synthetic",
        frames=frames,channels={k:case["channel"] for k in frames},phase_halfwidth_rad=half,
        contrasts=dict(D=contrast,S=dict(contrast,coefficients=dict(plus=1,minus=1))))
    row = result["designs"]["spot"]["scenarios"]["nominal"]
    print(half,row["contrasts"])
    return row["contrasts"]

full = read(math.pi)
narrow = read(.1)
for j,level in enumerate(case["case"]["r"]["levels"]):
    mode = level["finite"]["beam"]["receivers"][0]
    amplitude = math.sqrt(mode["signal_W"])*1e-4
    assert all(math.isclose(v,s*amplitude) for v,s in zip(full["D"]["current_ranges_A"][j],(-1,1)))
    a,b = full["S"]["current_ranges_A"][j]
    assert a==b and math.isclose(a,.5*(mode["signal_W"]+1e-8)+2e-10)
    assert max(narrow["D"]["current_ranges_A"][j])<0
# Two wavelengths with gains changing at zero crossings. ±sin share one angle.
assert process._phase_range([[0,0,1],[0,0,-1]],[[1,3],[2,4]],math.pi)==[-3,3]
assert process._phase_range([[-1,1,0]],[[1,3]],math.pi)==[-6,0]
