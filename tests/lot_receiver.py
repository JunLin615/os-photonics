"""Standalone reconstruction of archived receiver powers and calibration bounds."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_photonics import archive, lot_receiver

root = Path(__file__).resolve().parents[1]
tol = dict(atol_W=1e-16,atol_A=1e-16,rtol=0)
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"lot.zip"
    subprocess.run([sys.executable,"-I",root/"examples/lot_process.py",path],
                   stdout=subprocess.DEVNULL,check=True)
    cmd = [sys.executable,"-I","-S",lot_receiver.__file__,path,
           "--atol_W","1e-16","--atol_A","1e-16","--rtol","0"]
    result = json.loads(subprocess.check_output(cmd,cwd=tmp))
    assert result["status"] == "match" and len(result["rows"]) == 12
    print(max(abs(x) for row in result["rows"] for x in row["errors"].values()))
    record = lot_receiver.read(path)
    request = record["input"]
    job = request["arguments"]
    dep = job["deposition"]
    dep["constants"] = dep["constants"].replace(",2,0",",2,.02")
    assert lot_receiver.compare(record,**tol)["status"] == "mismatch"
    ray = job["protocol"]["receiver"]["bands"][1]["rays"][0]
    ray.update(wavelength_nm=800,angle_deg=45,polarization="unpolarized")
    second = Path(tmp)/"other.zip"
    archive.write(second,[dict(id="lot",request=request)],share_paths=True,source="synthetic")
    updated = lot_receiver.read(second)
    assert lot_receiver.compare(updated,**tol)["status"] == "match"
    assert [r["count"] for r in result["operating"]] == [2,2,1,1,1,1]
    reference = job["protocol"]["detector_files"]["pump"]
    job["response_shapes"] = dict(tilt=dict(pump=dict(reference,text=reference["text"].replace(
        ",.001,.001,",",.001,.0011,"))))
    job["continuous"].update(unit_weights=dict(A=dict(baseline=2,tilt=1),B=dict(baseline=0,tilt=1)),
                             endpoint_groups=dict(baseline="same",tilt="same"),
                             reference_weights=dict(baseline=1,tilt=0))
    third = Path(tmp)/"mixed.zip"
    archive.write(third,[dict(id="lot",request=request)],source="synthetic")
    mixed = lot_receiver.read(third)
    checked = lot_receiver.compare(mixed,**tol)
    assert len(checked["operating"]) == 6 and checked["status"] == "match"
    mixed["result"]["materials"]["baseline"]["pass_count"][0] = 999
    assert lot_receiver.compare(mixed,**tol)["status"] == "mismatch"
