"""One synthetic folder through deposition, instrument, holdouts and lot acceptance."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from os_photonics import archive, lot_files, lot_report
from os_photonics.utilities import guide

destination, = sys.argv[1:]
with TemporaryDirectory() as tmp:
    root = Path(tmp)

    def csv(name, text):
        (root / name).write_bytes(text.encode())
        return dict(csv_file=name)

    job = guide("coating_manifest")["example"]
    job.update(source="synthetic drift challenge", manifest=csv("units.csv","unit,spectrum\nA,a1\nB,b1\n"))
    protocol = job["protocol"]
    layer = protocol["design"].pop("candidates")[0]["stack"]["layers"][0]
    del layer["n"]
    spec = dict(kind="synthetic", source="synthetic deposition", batch="D",
                instrument="ideal", conditions=dict(substrate_n=1), layers=[layer])
    thickness = "site,x_mm,y_mm,weight,layer,material_id,thickness_nm\ncenter,0,0,1,0,H,150\n"
    constants = "material_id,wavelength_nm,n,k\nH,400,2,0\nH,600,2,0\nH,1200,2,0\n"
    job["deposition"] = dict(spec=spec, constants=csv("nk.csv",constants),
                             thickness={u:csv(u+".csv", thickness) for u in "AB"})
    job["material_tables"] = dict(
        late=dict(source="synthetic late shift", drift=csv("shift.csv","unit,layer,delta_nm\nA,0,0\nB,0,50\n"),
                  constants=csv("late.csv", constants.replace("1200,2,", "1200,2.001,"))),
        early=dict(source="synthetic early shift", drift=csv("early.csv","unit,layer,delta_nm\nA,0,50\nB,0,0\n")))
    witness, = protocol["files"]
    witness["text"] = csv("witness.csv",witness["text"])
    profile = dict(source="synthetic slit", offsets=[[0,0,3],[50,0,1]])
    for key, value in zip(("a1","b1"), (34.4,34.5)):
        row = job["spectra"][key]
        row.update(band=profile, text=csv(key+".csv",row["text"].splitlines()[0]+f"\n400,0,s,{value},1\n"))
    receiver = protocol["receiver"]
    receiver["calibration"]["specimens"][1]["site"] = "center"
    for band in receiver["bands"]:
        band["rays"][0]["site"] = "center"
    meter = protocol["detector_files"]["pump"]
    header = meter["text"].splitlines()[0]+",abs_error_A,abs_error_W\n"
    meter["text"] = csv("meter.csv",header+"400,0,s,.001,.001,.0001,0\n")
    reference = dict(meter,source="synthetic independent",text=csv("ref.csv",
                     header+"400,0,s,.001,.001,.000001,0\n"))
    job["continuous"] = dict(shared_rows=True, source="synthetic", drift_A=[0,0], references=dict(pump=reference))
    job["exposure_files"] = [csv("exposures.csv",job["exposure_files"][0]+"B,pump,B,synthetic,false,.00064,.00001\n")]
    job["verification"] = [dict(unit="B", site="center", spectrum=dict(
        kind="synthetic", source="synthetic independent", instrument="ideal", specimen="B",
        wavelength_unit="nm", power_unit="percent", text=csv("fresh.csv",
        "wavelength,angle_deg,polarization,R,abs_error_R\n450,0,s,30,1\n")))]
    path = root / "lot.json"
    path.write_text(json.dumps(job), encoding="utf-8")
    entry = lot_files.write(path, destination, source=job["source"])
    assert entry["ok"], entry

saved = archive.read(destination,"lot")
assert next(archive.replay(destination, atol=0, rtol=0))["ok"]
result = saved["result"]
assert result["pass_count"] == [1,2]
assert [r["pass_count"] for r in result["materials"].values()] == [[2,2],[1,1],[1,1]]
assert [m["agreement"] for m in result["verification"][0]["models"]] == [
    "compatible","incompatible","compatible"]
rows = list(lot_report.rows(saved, view="currents"))
assert [r["drift_nm"] for r in rows] == [None,None,[0],[50],[50],[0]]
print(lot_report.export_csv(saved, view="currents"))
