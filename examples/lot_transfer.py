"""Synthetic offline two-part folder with later calibration and independent spectra."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from os_photonics import archive, lot_files, lot_report
from os_photonics.utilities import guide

first, second = sys.argv[1:]
with TemporaryDirectory() as work:
    root = Path(work)

    def csv(name, text):
        (root / name).write_bytes(text.encode())
        return dict(csv_file=name)

    def run(name, arguments, destination, previous=None):
        path = root / name
        path.write_text(json.dumps(arguments), encoding="utf-8")
        entry = lot_files.write(path, destination, previous=previous, source="synthetic")
        assert entry["ok"], entry

    job = guide("coating_manifest")["example"]
    job["source"] = "synthetic two-part lot"
    job["manifest"] = csv("roster.csv", "unit,spectrum\nA,a1\nB,b1\n")
    a = job["spectra"]["a1"]
    job["spectra"]["b1"] = dict(a, text=csv("b.csv", a["text"].replace(",36,", ",35,")))
    a["text"] = csv("a.csv", a["text"])
    job["required_holdouts"] = ["pump","signal"]
    job["exposure_files"] = [csv("readings.csv", """unit,band,source,kind,saturated,raw_A,tolerance_A
A,pump,A,synthetic,false,.00076,.000001
A,signal,A,synthetic,false,.00060,.000001
B,pump,B,synthetic,false,.00076,.000001
B,signal,B,synthetic,false,.00060,.000001
""")]
    files = job["protocol"]["detector_files"]
    meter = files["pump"]
    header = meter["text"].splitlines()[0]
    meter["text"] = csv("flat.csv", header+"\n400,0,s,.001,.001\n1200,0,s,.001,.001\n")
    files["signal"] = meter
    tilted = dict(meter, source="synthetic tilt",
                  text=csv("tilt.csv", header+"\n400,0,s,.001,.00125\n1200,0,s,.001,.00075\n"))
    job["response_shapes"] = {"tilt": dict(pump=tilted, signal=tilted)}
    job["continuous"] = dict(source="synthetic", drift_A=[0,.0001])
    run("lot.json", job, first)

    def observed(name, row, **options):
        spec = dict(source="independent synthetic", instrument="ideal", kind="synthetic",
                    specimen="A", wavelength_unit="nm", power_unit="percent",
                    text=csv(name,"wavelength,angle_deg,polarization,R,abs_error_R\n"+row+"\n"))
        return dict(unit="A", spectrum=spec, **options)

    reference = dict(meter, source="synthetic reference", text=csv("reference.csv",
                     header+",abs_error_A,abs_error_W\n400,0,s,.001,.001165,.0000001,.0000001\n"
                     "1200,0,s,.001,.000915,.0000001,.0000001\n"))
    profile = dict(source="synthetic", offsets=[[0,0,3],[50,0,1]])
    extra = dict(blend_references=dict(pump=reference),
                 verification=[observed("slit.csv","400,0,s,34.4,1",band=profile),
                               observed("oblique.csv","532,45,s,3.66,1")])
    run("later.json", extra, second, first)

for filename, bounds in [(first,[0,2]), (second,[2,2])]:
    saved = archive.read(filename,"lot")
    assert saved["result"]["pass_count"] == bounds
    assert next(archive.replay(filename, atol=0, rtol=0))["ok"]
assert saved["result"]["joint_verification"][0]["models"][0]["agreement"] == "compatible"
print(lot_report.export_csv(saved))
