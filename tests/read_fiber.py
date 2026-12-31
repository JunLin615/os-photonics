"""Standard-library field export preserves signed power and physical coordinates."""
import csv
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from os_photonics import archive
from os_photonics.utilities import guide

job = guide("fiber_trace")["example"]
job.update(start_nm=-100, points_nm=[[0,0],[220,70]], distances_nm=[100,300])
row = dict(id="link", request=dict(utility="fiber_trace", arguments=job))
with tempfile.TemporaryDirectory() as tmp:
    path = Path(tmp)/"sample.zip"
    weights = Path(tmp)/"areas.json"
    archive.write(path, [row], source="synthetic")
    script = Path(__file__).resolve().parents[1]/"examples"/"read_fiber.py"
    command = [sys.executable,"-I","-S",str(script),str(path),"link","1"]
    plane = json.loads(subprocess.check_output(command))
    assert plane["z_nm"] == 200 and plane["frequency_Hz"] == "193e12"
    expected = archive.read(path,"link")["result"]["planes"][1]["samples"]
    assert plane["samples"] == expected
    weights.write_text("[11,23]")
    data = subprocess.check_output(command+["--csv","--areas",str(weights)], text=True)
    rows = list(csv.DictReader(io.StringIO(data)))
    assert rows[1]["weight_nm2"] == "23" and rows[1]["y_nm"] == "70"
    assert float(rows[1]["Hz_imag_A_m"]) == expected[1]["H_A_m"][2][1]
    assert float(rows[0]["flux_z_W_m2"]) == expected[0]["flux_z_W_m2"]
    weights.write_text("[11]")
    assert subprocess.run(command+["--areas",str(weights)],capture_output=True).returncode != 0
