"""Read local deposition files, validate at one site and illuminate two sites."""
import json
from math import isclose
from pathlib import Path

from os_photonics import solve
from os_photonics.deposition import import_batch


def request():
    root = Path(__file__).resolve().parent
    q = import_batch(json.loads((root / "batch.json").read_text()),
                     root / "constants.csv", root / "thickness.csv")
    points = q["scenarios"][0]["points"]
    site_map = dict(source="synthetic direct offsets", provenance=q["provenance"],
                    material_ids=[x["material_id"] for x in q["layers"]], points=points)
    sample = dict(wavelength_nm=600, angle_deg=0, polarization="s")
    obs = dict(source="synthetic Airy", kind="synthetic", instrument="ideal",
               quantity="R", sigma=.01, samples=[dict(sample, weight=1)])
    calibration = dict(
        site_map=site_map, delta_chi2=1,
        specimens=[dict(id="glass", source="witness", substrate_n=1.5,
                        layers=[dict(index=0, scale=1)]),
                   dict(id="spot", source="actual part", use_product=True, site="edge")],
        observations=[dict(obs, id="ref", specimen="glass", split="fit", value=.04),
                      dict(obs, id="edge", specimen="spot", split="holdout", value=.36)])
    bands = [dict(id=name, quantity="R", max=.1,
                  rays=[dict(sample, site="center", power_W=1-edge),
                        dict(sample, site="edge", power_W=edge)])
             for name, edge in [("central", .25), ("shifted", .75)]]
    return dict(task="coating_batch", source=q["provenance"]["source"],
                candidates=[dict(id="A", stack=dict(substrate_n=q["substrate_n"], layers=q["layers"]))],
                calibration=calibration, max_fit_chi2=1, max_holdout_chi2=1, bands=bands)


if __name__ == "__main__":
    job = request()
    report = solve(job)["result"]
    row = report["products"][0]
    assert row["fit"] == row["holdout"] == "pass"
    assert row["failed"] == ["shifted"]
    for band, expected in zip(row["bands"], [.09, .27]):
        assert isclose(band["known_R_W"], expected)
        print(band["id"], band["known_R_W"], band["status"])
    for item, expected in zip(row["site_models"], [0, .36]):
        model = dict(item["model"], wavelength_nm=600, angle_deg=0, polarization="s")
        assert isclose(solve(model)["result"]["R"], expected, abs_tol=1e-12)
