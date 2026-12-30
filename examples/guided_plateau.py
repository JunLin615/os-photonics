"""Independent low-frequency checks on a synthetic sinusoidal drive."""
import json
from math import acos, pi
from os_photonics.guided_plateau import plateau
from os_photonics.guided_recovery import _memory
from os_photonics.guided_thermal_report import example


if __name__ == "__main__":
    data = example("weighted")
    memory = _memory(data["thermal"])
    rates = [v/memory for v in (.25, .5, .75, .95)]
    for n in (64, 256):
        for floor in (.66, .68, .72, .8, .9):
            durations = [v*memory for v in (.25, .5, 1, 2, 4, 8)]
            rows = [plateau(pump=data["pump"], thermal=data["thermal"], bath_K=300.,
                            floor_W=floor, segments=n, rounds=24, guard_K=1e-5,
                            step_s=d, rates_per_s=rates) for d in durations]
            limit = min((r["limit_s"] for r in rows if r["status"] == "exit"), default=None)
            width = acos((floor-.6)/.36)/pi
            covered = [f for f in (.04, .05, .08, .03, .02, .01, .005, .001)
                       if limit and width/(f*1000**.5/4e-4) >= limit]
            print(json.dumps(dict(segments=n, floor_W=floor, limit_s=limit, covered=covered,
                                  steps_s=durations, rows=rows), allow_nan=False), flush=True)
