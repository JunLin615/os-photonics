"""Synthetic instrument CSV -> competing films -> fresh system conditions."""
import csv
import json
from math import pi, sin, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

from os_photonics import solve
from os_photonics.spectra import observations, read_spectrum


def airy(wavelength, angle):
    # TE, free-standing n=2 film, d=150 nm. Evaluate scalar Airy intensity
    # using a single-interface reflectance independent of the solver.
    theta = angle*pi/180
    front, film = (sqrt(n*n-sin(theta)**2) for n in (1, 2))
    r = ((front-film)/(front+film))**2
    phase = 2*pi*film*150/wavelength
    return (1-r)**2 / ((1-r)**2 + 4*r*sin(phase)**2)


def synthetic_table(path, conditions):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["wavelength", "angle_deg", "polarization", "T", "sigma_T"])
        for w, a in conditions:
            writer.writerow([w, a, "s", 100*airy(w, a), 0.2])
    return read_spectrum(path, source="synthetic Airy transmission", kind="synthetic",
                         specimen="free film", instrument="ideal monochromatic",
                         wavelength_unit="nm", power_unit="percent")


def study(directory):
    fit = synthetic_table(directory / "fit.csv", [(600, 0)])
    check = synthetic_table(directory / "holdout.csv", [(400, 0), (532, 45)])
    rows = observations(fit, split="fit", quantity="T")
    held = observations(check, split="holdout", quantity="T")
    rays = [dict(wavelength_nm=w, angle_deg=a, power_W=0.5, band="pump",
                 polarization="s", point_m=[0, 0, 0]) for w, a in [(532, 40), (532, 50)]]
    request = dict(task="profile", layer=0, bounds_nm=[109, 356], intervals=40,
                   tolerance_nm=1e-6, stack=dict(substrate_n=1, layers=[{}]),
                   materials=[dict(id="H", n=2)], observations=rows+held, delta_chi2=1)
    result = solve(request)["result"]
    baseline = solve(dict(request, observations=rows))["result"]
    assert result["retained"] == baseline["retained"]
    predictions = []
    for i in result["retained"]:
        d = result["minima"][i]["thickness_nm"]
        stack = dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)])
        band = solve(dict(task="beam", source="synthetic", stack=stack, rays=rays))
        score = next(row for row in result["scores"] if row["index"] == i)
        predictions.append(dict(thickness_nm=d, fit_chi2=score["fit_chi2"],
                                holdout_chi2=score["holdout_chi2"],
                                transmitted_W=band["result"]["bands"]["pump"]["transmitted_W"]))
    predictions.sort(key=lambda p: p["thickness_nm"])
    assert len(predictions) == 2
    assert predictions[0]["holdout_chi2"] < 1e-8
    assert predictions[1]["holdout_chi2"] > 30000
    expected = sum(airy(ray["wavelength_nm"], ray["angle_deg"])*ray["power_W"] for ray in rays)
    assert abs(predictions[0]["transmitted_W"]-expected) < 1e-7
    external = solve(dict(task="beam", source="synthetic", spectrum=check, rays=rays))
    direct = external["result"]["bands"]["pump"]
    assert direct["uncovered_W"] == 1
    return dict(predictions=predictions, independent_reference_W=expected,
                power_only_bounds=direct["transmission_bounds"])


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        print(json.dumps(study(Path(folder))))
