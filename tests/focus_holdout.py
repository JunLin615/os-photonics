"""Independent synthetic balanced-port powers against offline replay."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from os_photonics import solve
from os_photonics.cubepolar import build, check_focus

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8)
receive = dict(source="synthetic",reference_sqrt_W=[1e-4,0],phase_rad=[0,1])
objective = dict(na=1.4,inner_na=.8,analyzer=[1,0,0],receive=receive)
support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil,collection=objective)
case = dict(task="array_patch",source="synthetic",periods=[1,1],
            indices=[[[1.4,.04]]],pixel_nm=30,support=support)
packet = build(case,wavelengths_nm=[532])
jones = [[.6,0],[0,.8]]
exposures = dict(green=dict(wavelength_nm=532,ensemble=[[1,*jones]]))
actual = solve(dict(case,operation="finite",wavelength_nm=532,
                    support=dict(support,polarization=jones)))["result"]["finite"]["beam"]["receive"]
rows = [dict(exposure="green",wavelength_nm=532,channel=0,step=i,phase_rad=f["phase_rad"],
             **{k:[f[k]-1e-16,f[k]+1e-16] for k in ("plus_W","minus_W")})
        for i,f in enumerate(actual["frames"])]
holdout = dict(kind="synthetic",source="separate direct solve",rows=rows)
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"packet.json"
    path.write_text(json.dumps(packet,allow_nan=False))
    reader = Path(__file__).resolve().parents[1]/"os_photonics"/"cubepolar.py"
    reply = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path)],
                       input=json.dumps(dict(exposures=exposures,holdout=holdout)),text=True))
assert reply["status"]=="consistent" and reply==check_focus(packet,exposures,holdout)
def report(records):
    return check_focus(packet,exposures,dict(holdout,rows=records))
assert report(rows[:1])["status"]=="unresolved"
assert report([rows[0],dict(rows[1],plus_W=[0,None])])["checks"][1]["status"]=="censored"
assert report([dict(rows[0],plus_W=[.01,None])])["status"]=="inconsistent"
for bad in [rows*2,[dict(rows[0],phase_rad=2)]]:
    try:
        report(bad)
    except ValueError:
        continue
    raise AssertionError("accepted duplicate or mismatched observation")
