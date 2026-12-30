"""Retain earlier power floors and test rise to the crest of a sinusoid."""
import json
from math import cos, pi, acos
from os_photonics.guided_plateau import plateau
from os_photonics.guided_recovery import _memory
from os_photonics.guided_thermal_report import example


if __name__ == "__main__":
    data = example("weighted")
    tau = _memory(data["thermal"])
    ratios = (.04, .05, .08, .03, .02, .01, .005, .001, .015, .025, .035, .045)
    f0 = 1000**.5/4e-4
    for n in (64, 256):
        spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=300., segments=n,
                    rounds=24, guard_K=1e-5, rates_per_s=[v/tau for v in (.25, .5, .75, .95)],
                    mode_rates_per_s=[v/tau for v in (.75, 1., 1.1, 1.2, 1.23, 1.25)])
        for floor in (.66, .68, .72, .8, .9):
            rows = [plateau(**spec, floor_W=floor, step_s=v*tau) for v in (.25, .5, 1, 2, 4, 8)]
            width = acos((floor-.6)/.36)/pi
            limit = min((r["limit_s"] for r in rows if r["status"] == "exit"), default=None)
            covered = [f for f in ratios if limit and width/(f*f0) >= limit]
            print(json.dumps(dict(segments=n, floor_W=floor, limit_s=limit, covered=covered,
                                  rows=rows), allow_nan=False), flush=True)
        for f in ratios:
            rows = []
            for end in (0., 1/16, 1/8, 3/16, 1/4):
                step = (.5+end)/24
                floors = [.6+.36*min(cos(2*pi*(-.5+j*step)), cos(2*pi*end)) for j in range(24)]
                rows.append(plateau(**spec, floor_W=floors, step_s=step/(f*f0)))
            print(json.dumps(dict(segments=n, ratio=f, rows=rows), allow_nan=False), flush=True)
