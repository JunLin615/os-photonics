import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from os_photonics import archive
from os_photonics.aperture_path import solve
from os_photonics.utilities import guide

script = Path(__file__).resolve().parents[1]/"examples"/"read_image.py"
case = guide("aperture_camera")["example"]
case.update(criterion=dict(holdout_ids=["blind"], max_chi2=4))
case["modes"][0]["path"]["steps"][1]["mask"] = [[[0,1]]*3]*3
with TemporaryDirectory() as directory:
    file = Path(directory)/"camera.zip"
    row = dict(id="A", request=dict(utility="aperture_camera", arguments=case))
    archive.write(file, [row], source="synthetic")
    result = archive.read(file, "A")["result"]
    cmd = [sys.executable, "-I", "-S", str(script), str(file), "A"]
    out = json.loads(subprocess.check_output(cmd))
    assert out["inputs"] == case and out["observation"]["acceptance"] == result["acceptance"]
    cmd += ["--mode", "green", "--step", "0"]
    data = list(csv.DictReader(subprocess.check_output(cmd, text=True).splitlines()))
    assert len(data) == 54 and data[0]["record_sha256"] == out["sha256"]
    assert [float(data[-1][k+"_nm"]) for k in "xyz"] == [80,100,940]
    values = {r["component"]: complex(float(r["real"]), float(r["imag"])) for r in data[:6]}
    first, second = result["modes"][0]["path"]["steps"]
    for prefix, pair in [("E", first["plane"]["ex"][0][0]), ("H", first["H_A_m"]["x"][0][0])]:
        assert abs(.8*values[prefix+"x"]-.6*values[prefix+"z"]-complex(*pair)) < 1e-10
    restarted = solve(**json.loads(subprocess.check_output(cmd+["--restart"])))["steps"][0]
    assert restarted["plane"] == second["plane"] and restarted["detector"] == second["detector"]
    broken = Path(directory)/"broken.zip"
    with ZipFile(file) as original, ZipFile(broken,"x") as destination:
        destination.writestr("manifest.json", original.read("manifest.json"))
        destination.writestr("1.json", original.read("1.json")+b" ")
    cmd[4] = str(broken)
    run = subprocess.run(cmd, capture_output=True)
    assert run.returncode and b"digest mismatch" in run.stderr
