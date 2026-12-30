"""Replay the same unordered totals with uncertain means. #1110 comment 8236130274."""
from itertools import permutations
from pathlib import Path
from os_photonics.line_force import prepare
import json
import sys
from flint import arb, ctx
from os_photonics.line_label_set import conditional_labels, assignment_range, pair_orders
from os_photonics.line_readback import render_force


def study(stream, pairwise=False):
    models = json.loads((Path(__file__).resolve().parents[1]/"examples/isopower.json").read_text())
    bases = {}
    for row in map(json.loads, stream):
        if row["mode"] != "set":
            continue
        pair = row["pair"]
        if pair not in bases:
            bases[pair] = prepare(radius_nm="142.08", models=models[pair]["models"],
                                  lines=[dict(wavelength_nm=w, irradiance_W_m2=500) for w in ("531.95", "532.05")])
        forces = [[sum(b*(arb(d)+s*arb(row["half"])).cos() for (a, b), d, s in
                       zip(model, row["delta"], (side, -side))) for side in (-1, -1, 1, 1)]
                  for model in bases[pair]]
        truth = [(9*a+9*b+c+d)/20 for a, b, c, d in forces]
        tag = row["ppm"]
        means = [16*(2500*(10**6+k*tag)+5) for k in (3, 1, -1, -3)]
        for error in (0, 2, 10):
            if pairwise:  # #1110 comment 8236165726
                allowed = pair_orders(means, row["counts"], ".001", relative_ppm=error)
                possible = [sorted(set(col)) for col in zip(*allowed)]
                kept = tuple(row["perm"].index(i) for i in range(4)) in allowed
                matchings = len(allowed)
                bounds = []
                for v in forces:
                    stored = [v[i] for i in row["perm"]]
                    values = [sum(w*stored[j] for w, j in zip((9, 9, 1, 1), p))/20 for p in allowed]
                    bounds.append(min(x.lower() for x in values).union(max(x.upper() for x in values)))
            else:
                possible = conditional_labels(means, row["counts"], ".001", relative_ppm=error)["possible"]
                assert all(set(a) <= set(b) for a, b in zip(row["possible"], possible))
                if not error:
                    assert row["possible"] == possible
                kept = all(row["perm"].index(i) in r for i, r in enumerate(possible))
                matchings = sum(all(j in r for j, r in zip(p, possible)) for p in permutations(range(4)))
                bounds = [assignment_range([v[i] for i in row["perm"]], [9, 9, 1, 1], possible) for v in forces]
            text, signs = render_force(bounds, arb("1e-28"))
            if not pairwise and error == 0:
                assert signs == row["signs"]
            yield dict(force_N=text, signs=signs, overlap=all(v.overlaps(t) for v, t in zip(bounds, truth)),
                       pair=row["pair"], delta=row["delta"], half=row["half"], draw=row["draw"],
                       ppm=tag, error=error, possible=possible, kept=kept, matchings=matchings)


if __name__ == "__main__":
    with ctx.workprec(224):
        for result in study(sys.stdin, pairwise=sys.argv[1:] == ["--pairs"]):
            print(json.dumps(result, allow_nan=False))
