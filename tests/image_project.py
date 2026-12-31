from pathlib import Path
from tempfile import TemporaryDirectory
import runpy

from os_photonics import archive
from os_photonics.aperture_camera import assess

example = runpy.run_path(str(Path(__file__).resolve().parents[1]/"examples"/"image_project.py"))
data = example["synthetic"]()
with TemporaryDirectory() as tmp:
    path = Path(tmp)/"image.zip"
    example["save"](path, "a"*40, **data)
    report = example["review"](path)
    assert report["environment"]["status"] == "same"
    assert all(row["ok"] for row in report["replay"])
    for name, decision in zip(data["cases"], ["pass", "fail", "unresolved"]):
        study = archive.read(path, name)
        assert study["source"] == data["source"]
        assert study["input"]["arguments"] == data["cases"][name]
        assert study["result"]["acceptance"]["status"] == decision
    comparison = archive.read(path, "nominal")["result"]["comparison"]
    for limit, expected in [(4, "unresolved"), (.1, "fail")]:
        result = assess(comparison, holdout_ids=["blind","absent"], max_chi2=limit)
        assert result["status"] == expected and result["frames"][1]["reason"] == "missing_frame"
    comparison["frames"][0]["split"] = "fit"
    assert assess(comparison, holdout_ids=["blind"], max_chi2=4)["frames"][0]["reason"] == "not_held_out"
