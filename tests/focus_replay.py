"""Installed archive of gated readout and a dispersive pulse."""
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

from os_photonics import archive
from os_photonics.utilities import guide

check = runpy.run_path(str(Path(__file__).with_name("utility_replay.py")))["check"]
record = guide("focus_feedback")["example"]
pulse = guide("yee3d")["example"]
pulse["cells"][0].update(lorentz=[dict(omega_rad_s=2.5e15,gamma_s_inv=4e13,delta_epsilon=1.5)])
pulse.update(absorber=dict(layers=6,strength=12),wavelengths_nm=[420,600],
             heat=dict(origin_m=[0]*3,end_steps=[10,20,40],fractions=[.7]))
steady = {k:v for k,v in record.items() if k not in ("capacity_J_K","times_s","power_scale")}
assert check("focus_feedback",guide()["focus_feedback"])["status"]=="computed"
rows = [dict(id=key,request=dict(utility=name,arguments=case)) for key,name,case in (
    ("gated","focus_feedback",record),("steady","focus_feedback",steady),("pulse","yee3d",pulse))]
with TemporaryDirectory() as folder:
    path = Path(folder)/"mixed.zip"
    archive.write(path,rows,source="synthetic independent optical cases")
    runs = list(archive.replay(path,atol=0,rtol=0))
    assert len(runs)==3
    for row in runs:
        print(row["id"],row["compared_numbers"])
        assert row["ok"] and row["matches"] and row["saved_status"]=="computed"
    intervals = archive.read(path,"gated")["result"]["intervals"]
    assert intervals[1]["input_J"]==0 and intervals[1]["stored_change_J"]<0
