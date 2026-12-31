"""Synthetic Airy checks, complete rear coating replay, and split isolation."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

from os_photonics import solve
from os_photonics.coating_files import run


with tempfile.TemporaryDirectory() as root:
    examples = solve({"task": "examples"})
    design = examples["design"]
    design["scenarios"] = []
    receiver = examples["coating_batch"]
    del receiver["candidates"], receiver["calibration"]["observations"]
    receiver["calibration"]["specimens"][1] = dict(id="part", source="full plate", use_product=True)
    common = dict(instrument="ideal", source="synthetic Airy", kind="synthetic",
                  quantity="R", power_unit="percent", wavelength_unit="um")
    fit, held = (Path(root) / filename for filename in ("witness.csv", "part.csv"))
    header = "wavelength,angle_deg,polarization,R,sigma_R\n"
    fit.write_text(header + ".6,0,unpolarized,4,1\n")
    held.write_text(header + ".4,0,s,36,1\n")
    files = [dict(common, path=str(fit), specimen="witness", split="fit"),
             dict(common, path=str(held), specimen="part", split="holdout")]
    job = dict(design=design, receiver=receiver, files=files)
    report = run(**job)
    output = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.coating_files"],
                                     input=json.dumps(job), text=True)
    assert json.loads(output) == report
    assert solve(report["batch"]["input"]) == report["batch"]
    assert len(report["checks"]) == 2
    assert [x["grades"]["holdout"] for x in report["checks"]] == ["pass", "fail"]
    assert all(x["status"] == "fail" for x in report["checks"])
    assert report["design"]["result"]["evaluated"][2]["cases"][0]["violations"] == [0]
    before = report["batch"]["result"]["calibration"]["retained"]
    held.write_text(header + ".4,0,s,0,1\n")
    after = run(**job)
    assert before == after["batch"]["result"]["calibration"]["retained"]
    assert [x["grades"]["holdout"] for x in after["checks"]] == ["fail", "pass"]
    assert report["sources"][1]["raw_sha256"] != after["sources"][1]["raw_sha256"]
    files[0]["band"] = dict(source="synthetic", coordinate="nm", width=1, bins=2)
    receiver["calibration"]["process"][0]["max_nm"] = 120
    blocked = run(**job)
    assert blocked["status"] == "process_rejected" and blocked["checks"] == []
    assert len(blocked["batch"]["result"]["exclusions"]) == 2
    del receiver["calibration"]["process"]
    for c in design["candidates"]:
        c["stack"].update(substrate_n=1.5, substrate_thickness_nm=1e6, coherence=0,
                          back_layers=[dict(c["stack"]["layers"][0])])
    design["scenarios"] = [dict(id="thin", material_relative={"H": -.01})]
    report = run(**job)
    assert len(report["batch"]["input"]["calibration"]["observations"][0]["samples"]) == 4
    scores = report["batch"]["result"]["calibration"]["scores"]
    assert len(scores) == 4
    for s in scores:
        stack = report["design"]["result"]["products"][s["index"]]["stack"]
        manual = solve(dict(stack, task="backside", wavelength_nm=400, angle_deg=0, polarization="s"))
        assert abs(s["residuals"][1]["predicted"] - manual["result"]["R"]) < 1e-12
    design["candidates"] = design["candidates"][2:]
    assert run(**job)["status"] == "no_products"
    held.write_bytes(fit.read_bytes())
    try:
        run(**job)
    except ValueError as exc:
        assert "duplicate raw" in str(exc)
    else:
        raise AssertionError("reused fit data")
