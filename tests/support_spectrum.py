"""Check portable glass-side receiver against a held-out direct solve."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from os_photonics import solve, archive
from os_photonics.cubepolar import build, read_spectrum

case = dict(task="array_patch", source="synthetic doublet", pixel_nm=30, periods=[2,1],
            indices=[["film"]], irradiance_W_m2=1000, angle_deg=17, azimuth_deg=26,
            materials=dict(film=dict(source="synthetic", samples=[[500,1.5,.03],[600,1.4,.04]])),
            support=dict(n=1.5, gap_nm=60, collection=dict(na=1.3, analyzer=[0,1,0],
                receive=dict(source="synthetic", irradiance_W_m2=1000,
                             reference_sqrt_W=[1e-8,2e-9], phase_rad=[0,1]))))
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"study.zip"
    request = dict(utility="cubepolar", arguments=dict(request=case, wavelengths_nm=[532,620,600]))
    archive.write(path, [dict(id="table", request=request)], source=case["source"])
    packet = archive.read(path,"table")["result"]
assert packet["status"] == "partial" and packet["valid_wavelengths_nm"] == [532,600], packet
jones = [[.6,0],[0,.8]]
query = dict(angle_deg=17, azimuth_deg=26, ensemble=[[1,*jones]])
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"spectrum.json"
    path.write_text(json.dumps(packet, allow_nan=False))
    queries = [dict(query, wavelength_nm=w) for w in (532,620,570,600)]
    reader = Path(__file__).resolve().parents[1]/"os_photonics"/"cubepolar.py"
    rows = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path)],
                                             input=json.dumps(queries), text=True))
assert [r["status"] for r in rows] == ["computed","error","outside_domain","computed"]
for row in (rows[0],rows[-1]):
    result = solve(dict(case, jones=jones, wavelength_nm=row["wavelength_nm"],
                        operation="finite"))["result"]["finite"]["collection"]
    assert result["receive"]["status"] == "computed"
    for key in ("selected","collected"):
        assert abs(row[key+"_W"]-result[key+"_nm2"]*1e-15) < 1e-24
    assert abs(row["signal_W"]-result["receive"]["signal_W"]) < 1e-24
    for f,g in zip(row["frames"],result["receive"]["frames"]):
        for k in ("plus_W","minus_W","balanced_W"):
            assert abs(f[k]-g[k]) < 1e-24
    print(row["wavelength_nm"],row["signal_W"])
assert read_spectrum(packet, **dict(query,angle_deg=18,wavelength_nm=532))["status"] == "outside_domain"
mixed = read_spectrum(packet, 532, 17, 26, [[.5,*jones],[.5,[-.6,0],[0,-.8]]])
assert mixed["signal_W"] > 0 and mixed["frames"][0]["balanced_W"] == 0

from os_photonics.cubepolar import read_beam

device = {k:v for k,v in case.items() if k not in ("angle_deg","azimuth_deg")}
beam = build(device, wavelengths_nm=[532,600], incidence_deg=[[17,26],[-18,45]])
assert beam["status"] == "computed"
rays = [dict(query, weight=.3, wavelength_nm=532),
        dict(query, weight=.5, angle_deg=-18, azimuth_deg=45, wavelength_nm=600),
        dict(query, weight=.2, angle_deg=-19, wavelength_nm=600)]
with tempfile.TemporaryDirectory() as folder:
    path = Path(folder)/"beam.json"
    path.write_text(json.dumps(beam, allow_nan=False))
    summary = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path)],
                                                input=json.dumps(dict(rays=rays)), text=True))
assert summary["status"] == "partial" and summary["missing_weight"] == .2
assert summary["covered_weight"] == .8
direct = solve(dict(case, jones=jones, wavelength_nm=600, angle_deg=-18,
                    azimuth_deg=45, operation="finite"))["result"]["finite"]["collection"]["receive"]
assert direct["status"] == "computed"
for i,frame in enumerate(summary["covered_contribution"]["frames"]):
    for k in ("plus_W","minus_W","balanced_W"):
        assert abs(frame[k]-.3*rows[0]["frames"][i][k]-.5*direct["frames"][i][k]) < 1e-24
missing = read_beam(beam, [dict(rays[2], weight=1)])
assert missing["status"] == "unavailable" and "covered_contribution" not in missing

ledger = summary["covered_contribution"]["ledger"]
assert ledger["status"] == "computed", ledger
full = [solve(dict(case, jones=jones, wavelength_nm=w, angle_deg=a, azimuth_deg=b,
                   operation="finite"))["result"]["finite"] for w,a,b in [(532,17,26),(600,-18,45)]]
for k in ("work_W","scattering_W","absorption_W","balance_error_W"):
    assert abs(ledger[k]-.3*full[0][k]-.5*full[1][k]) < 1e-22
assert ledger["layer_W"] == [ledger["absorption_W"]]
print(ledger)

stack = dict(case)
del stack["indices"]
stack["layers"] = [dict(indices=[["film"]]),dict(indices=[[[1.55,.08]]])]
stack["missing"] = [[0,0,1]]
stack["support"] = dict(stack["support"],feedback_rtol=1e-11)
model = build(stack, wavelengths_nm=[532])
answer = read_spectrum(model, 532, 17, 26, query["ensemble"])
layers = solve(dict(stack, wavelength_nm=532, jones=jones,
                    operation="finite"))["result"]["finite"]["layer_W"]
assert answer["ledger"]["status"] == "computed"
assert len(answer["ledger"]["layer_W"]) == 2
for i,v in enumerate(layers):
    assert abs(v-answer["ledger"]["layer_W"][i]) < 1e-22
del model["rows"][0]["ledger"]
assert read_spectrum(model, 532, 17, 26, query["ensemble"])["ledger"]["status"] == "unavailable"
