"""One valid calibration, one saturated sample and a below-dark sample."""
import hashlib
import math
import tempfile
from pathlib import Path

from os_photonics import archive
from os_photonics.detector_csv import calibrate
from os_photonics.study import replay
from os_photonics.utilities import guide

text = ("wavelength_nm,angle_deg,polarization,reference_W,raw_A\r\n"
        "400,0,s,.002,.0011\r\n1200,0,s,.01,.003\r\n1200,0,p,.01,.00009\r\n")
meta = dict(source="synthetic", instrument="test", kind="synthetic",
            dark_A=.0001, saturation_A=.003)
job = guide("coating_record")["example"]
job["detector_files"] = {b["id"]:dict(meta, text=text) for b in job["receiver"]["bands"]}
for band in job["receiver"]["bands"]:
    band["detector"] = dict(min_A=.0003)
with tempfile.TemporaryDirectory() as root:
    csv_file = Path(root)/"sample.csv"
    csv_file.write_bytes(text.encode())
    meter = calibrate(csv_file, **meta)
    data = meter["response_table"]
    assert data["raw_sha256"] == hashlib.sha256(csv_file.read_bytes()).hexdigest()
    assert [x["reason"] for x in data["rejected"]] == ["saturated", "below_dark"]
    assert math.isclose(data["rows"][0]["responsivity_A_per_W"], .5)
    csv_file.unlink()
    target = Path(root)/"lot.zip"
    request = dict(utility="coating_record", arguments=job)
    archive.write(target, [dict(id="lot", request=request)], source="synthetic")
    study = archive.read(target, "lot")
    assert replay(study, atol=0, rtol=0)["matches"]
    batch = study["result"]["batch"]
    assert batch["input"]["bands"][0]["detector"]["response_table"] == data
    pump, signal = batch["result"]["products"][0]["bands"]
    assert math.isclose(pump["detector"]["raw_A"][0], .00042)
    assert signal["detector"]["samples"][0]["current_A"] is None
    assert signal["detector"]["status"] == "unresolved"
