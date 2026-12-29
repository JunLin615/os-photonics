"""Discrete, equally weighted synthetic bands. No production recommendation."""
import json
from math import sqrt

from os_photonics import solve


def candidate(center):
    layers = []
    for label, n in [("H", 2.15), ("L", 1.45)] * 8:
        material = dict(source="synthetic", samples=[
            [450, n+0.01, 0], [550, n, 0], [900, n-0.02, 0]])
        layers.append(dict(n=material, material_id=label, bounds_nm=[50, 110],
                           thickness_nm=center/4/sqrt(n*n-0.5)))
    return dict(id=f"D{center}", stack=dict(substrate_n=1.52, layers=layers))


def evaluate(angles, wavelengths):
    def samples(band):
        return [dict(angle_deg=a, wavelength_nm=w, polarization=p, weight=1)
                for a in angles for w in band for p in ("s", "p")]

    targets = [
        dict(id="leak", quantity="T", direction="min", weight=1, limit=0.15,
             reduction="worst", samples=samples([532])),
        dict(id="signal", quantity="T", direction="max", weight=1, limit=0.70,
             reduction="mean", samples=samples(wavelengths)),
    ]
    request = dict(task="design", source="synthetic", allowed_materials=["H", "L"],
                   candidates=[candidate(nm) for nm in (480, 490, 500, 510)],
                   scenarios=[dict(id="thick", relative=0.01), dict(id="thin", relative=-0.01)],
                   targets=targets)
    result = solve(request)["result"]
    for design in result["evaluated"]:
        for case in design["cases"]:
            for metric, target in zip(case["metrics"], targets):
                metric["worst_sample"] = target["samples"][metric["worst_index"]]
    return result


if __name__ == "__main__":
    screening = evaluate([42, 45, 48], range(555, 901, 20))
    selected = screening["feasible"][0]
    challenge = evaluate([40, 41, 43, 44, 46, 47, 49, 50], range(550, 901, 10))
    assert selected == "D500" and selected in challenge["feasible"]
    assert "D490" in screening["feasible"] and "D490" not in challenge["feasible"]
    failed = next(d for d in challenge["evaluated"] if d["id"] == "D490")
    thin = next(c for c in failed["cases"] if c["condition"] == "thin")
    leak = thin["metrics"][0]
    assert abs(leak["worst"] - 0.2034920820844492) < 1e-10
    assert leak["worst_sample"]["angle_deg"] == 50
    for label, data in [("screen", screening), ("challenge", challenge)]:
        print(json.dumps(dict(stage=label, selected=selected, feasible=data["feasible"],
                              constraints={d["id"]: d["binding"] for d in data["evaluated"]})))
