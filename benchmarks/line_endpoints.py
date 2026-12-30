"""One fixed spectral bias versus pointwise drift. #1110 comment 8233732983."""
import json
import sys
from pathlib import Path
from flint import arb, ctx
from os_photonics.line_monitor import prepare
from os_photonics.line_certificate import sample, lower

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_certificate import propose, tightened
from line_shared import compare


def study(rows):
    bases, grids = {}, {}
    for raw in rows:
        row = json.loads(raw)
        if row["mode"] != "exact" or row["reversal"]:
            continue
        key = row["pair"], row["dispersion"]
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        assert row["bias"] == "-.05"
        for mode, delta, limits in (("unknown", None, row["result"]["limits"]),
                                    ("exact", 0, tightened(row))):
            endpoints = {}
            for bias in ("-.051", "-.049"):
                checks = []
                for i, direction in enumerate(row["target_signs"]):
                    cache = key, bias, i
                    if cache not in grids:
                        grids[cache] = sample(model=bases[key][i], mixing=".25",
                                               bias_range=[bias, bias], segments=512)
                    grid = grids[cache]
                    slopes = propose(grid, limits, direction)
                    bound = lower(grid=grid, limits=limits, direction=direction, slopes_N=slopes)
                    checks.append(dict(lower_N=str(bound), sign=direction, slopes_N=slopes,
                                       passed=bool(bound > arb("1e-28"))))
                endpoints[bias] = dict(checks=checks)
            passed = all(c["passed"] for case in endpoints.values() for c in case["checks"])
            reversal = False
            if not passed:
                for bias, case in endpoints.items():
                    request = dict(row, bias=bias)
                    solution, = compare([json.dumps(request)], bases=bases, doses=[(mode, delta)])
                    case["trials"] = solution["shared"]
                    for trial in case["trials"]:
                        assert trial["verified"]
                        for c, value in zip(case["checks"], trial["force_N"]):
                            assert arb(c["lower_N"]) <= value*c["sign"]
                    reversal |= solution["reversal"]
            yield dict(pair=row["pair"], dispersion=row["dispersion"], s=row["s"],
                       draw=row["draw"], error=row["error"], mode=mode, setup=row["setup"],
                       frame=row["frame"], limits=limits, endpoints=endpoints,
                       passed=passed, reversal=reversal)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study(sys.stdin):
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
