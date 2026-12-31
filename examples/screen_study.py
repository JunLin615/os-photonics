"""Save a synthetic spectral sweep, then retrieve the brightest on-axis case."""
import argparse
import json
import math

from os_photonics import archive
from os_photonics.study import replay


def rows():
    width = 65
    pitch = 200
    x = [(i - width//2)*pitch for i in range(width)]
    material = dict(source="synthetic", samples=[[450, 1.55, 0], [600, 1.5, 0]])
    # Periodic in x and uniform along y. Vary stack thickness slowly so the
    # local normal-incidence approximation is useful as a first model.
    heights = [100*(1+math.cos(2*math.pi*i/width)) for i in range(width)]
    stacks = [[dict(n=material, thickness_nm=d)] for d in heights]
    pattern = dict(stacks=stacks, labels=[list(range(width))])
    beam = [[[math.exp(-(u/2000)**2), 0] for u in x]]
    for wavelength in (480, 510, 540, 570):
        request = dict(task="screens", wavelength_nm=wavelength, dx_nm=pitch,
                       dy_nm=pitch, field=beam, steps=[
                           dict(film_map=pattern, gap_nm=3000, save=True),
                           dict(mask=[[[math.exp(-(u/3000)**4), 0] for u in x]],
                                gap_nm=5000)])
        yield dict(id=str(wavelength), request=request,
                   paths=[["field", 0, width//2],
                          ["diagnostics", "planes", 1, "evanescent_fraction"]])


def inspect(filename):
    results = []
    for entry in archive.index(filename)["entries"]:
        if not entry["ok"]:
            raise ValueError(entry)
        field, edge = entry["selected"]
        results.append(dict(id=entry["id"], center_abs2=abs(complex(*field["value"]))**2,
                            evanescent_fraction=edge["value"]))
    best = max(results, key=lambda row: row["center_abs2"])
    study = archive.read(filename, best["id"])
    return dict(summary=results, selected_nm=study["input"]["wavelength_nm"],
                first_plane_nm=study["result"]["saved"][0]["z_nm"],
                replay_matches=replay(study, atol=1e-12, rtol=1e-12)["matches"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filename")
    args = parser.parse_args()
    archive.write(args.filename, rows(), source="synthetic, scalar periodic local film model")
    print(json.dumps(inspect(args.filename), indent=2))
