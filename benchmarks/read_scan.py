"""Read synthetic thermal_scan.py records with the current Photonics package."""
import json
import sys
from os_photonics import solve


def path(scan, axis):
    rows = scan["rows"]
    return dict(thermometry=[[r["time_s"], r[axis]] for r in rows],
                exposures=[[r["time_s"], r["time_s"], r["transmission"]] for r in rows])


def evaluate(data, model, rate, axis):
    scans = {s["direction"]: s for s in data["scans"]
             if s["model"] == model and s["rate_K_s"] == rate}
    query = dict(task="crossing", source=data["source"], axis=axis, level=data["crossing_T"],
                 sync_s=.05, error_T=.00005, error_K=.002,
                 up=path(scans[1], axis), down=path(scans[-1], axis))
    return solve(query)["result"]["width_K"]


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        data = json.load(stream)
    for rate, axis, expected in ((.05, "command_K", (1.2, 1.2)),
                                 (.025, "command_K", (.6, .8)),
                                 (.05, "sample_K", (0., .4))):
        a, b = [evaluate(data, m, rate, axis) for m in ("lag", "branch")]
        print(json.dumps(dict(axis=axis, rate_K_s=rate, lag=a, branch=b)))
        for bounds, x in zip((a, b), expected):
            assert bounds[0] <= x <= bounds[1]
        assert (a[1] < b[0]) == (expected[0] != expected[1])
