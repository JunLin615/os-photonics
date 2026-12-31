from pathlib import Path
import subprocess
import sys
import tempfile
from os_photonics import archive
from os_photonics.field_csv import solve as resume
from os_photonics.field_relay import solve
from os_photonics.utilities import guide

case = dict(guide("field_relay")["example"], image_z_nm=700,
            steps=[dict(save=True, gap_nm=125), dict(gap_nm=160)])
case["plane"]["field_unit_v_m"] = 3
script = Path(__file__).resolve().parents[1]/"examples"/"read_field.py"


def export(path, utility, arguments, *options):
    req = dict(utility=utility, arguments=arguments)
    archive.write(path, [dict(id="beam", request=req)], source="synthetic")
    return subprocess.check_output([sys.executable, "-I", "-S", str(script),
                                    str(path), "beam", *options], text=True)


with tempfile.TemporaryDirectory() as folder:
    text = export(Path(folder)/"relay.zip", "field_relay", case, "--step", "0")
    args = dict(source="synthetic relay", kind="simulated", phase="exp(-iwt)",
                text=text, origin_nm=case["target_origin_nm"], shape=case["shape"],
                dx_nm=300, dy_nm=200, steps=[dict(gap_nm=160)])
    resumed = resume(**args)
    direct = solve(**case)
    assert resumed["output_z_nm"] == direct["output_z_nm"] == 985
    for key in ("ex", "ey", "ez"):
        for row1, row2 in zip(resumed["output"][key], direct["output"][key]):
            for a, b in zip(row1, row2):
                assert abs(complex(*a)-3*complex(*b)) < 1e-12
    text = export(Path(folder)/"resume.zip", "field_csv", args)
    assert resume(**dict(args, text=text))["input_z_nm"] == 985
