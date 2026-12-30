"""Calibrated exposure scales at finite counts. #7 8235720651."""
import json
from ramp_standards import exposures
from os_photonics.ramp_dark import solve


def study(shared=False):
    for n, sign, i, args, refs in exposures():
        frames = [frame for state in args["states"] for frame in state["cells"][0].values()]
        for row in refs:
            row["plus_share"] = [.498, .502]
        for radius in (0., .0005, .001, .002, .005):
            for target in ("sample", "reference", "both"):
                for key, group in (("sample", frames), ("reference", refs)):
                    for row in group:
                        row.pop("signal_mean", None)
                        if target in (key, "both"):
                            row["signal_mean"] = [n*(1-radius), n*(1+radius)]
                result = solve(**args, references=refs, share_calibration=shared)
                b = result["difference_W"]
                yield dict(n=n, sign=sign, i=i, radius=radius, target=target, report=result,
                           covers=bool(b and b[0] <= 2e-6 <= b[1]),
                           positive=bool(b and b[0] > 0), negative=bool(b and b[1] < 0))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--shared", action="store_true")
    for row in study(parser.parse_args().shared):
        print(json.dumps(row, allow_nan=False))
