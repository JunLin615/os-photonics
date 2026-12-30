"""Replay shared gain and baseline witnesses. #7 comment 8226567203."""
import json
from os_photonics.port_counts import infer
from port_gain import experiment


def check(record):
    request = dict(record["request"], midpoints=True)
    result = infer(**request)
    true_segment = any(i <= 2 <= i+1 for i in result["active"])
    row = dict(key=record["key"], end=record["end"], request=request,
               result=result, true_segment=true_segment)
    samples = result.get("midpoints", {})
    if samples.get("status") == "witnessed":
        for side in ("lower", "upper"):
            q = [1]+samples[side]["state"]
            c, = samples[side]["calibrations"]
            assert abs(c["xi"]) <= 1 and abs(c["eta"]) <= 1
            for i, mean in enumerate(c["means"]):
                lo, hi = result["mean_intervals"][i]
                assert lo <= mean <= hi
                actual = (mean-c["dark"])/c["gain"]
                if i < 2:
                    assert abs(actual-i) <= 1e-13
                    continue
                frame = request["signals"][i-2]
                gain = 1+request["gain_slopes"][i-2]*c["eta"]
                signal = sum(a*b for a, b in zip(frame["coefficients"], q))
                pred = gain*signal+request["drift"][i-2]*c["xi"]+c["errors"][i]
                assert abs(c["errors"][i]) <= frame["error"] and abs(pred-actual) <= 1e-13
            for obs in request["observations"]:
                predicted = sum(a*b for a, b in zip(obs["coefficients"], q))
                lo, hi = obs["interval"]
                assert max(lo-predicted, predicted-hi) <= obs["error"]+1e-12
        row["gap_nW"] = [g*1e6 for g in samples["gaps"]]
        row["passed"] = max(row["gap_nW"]) <= .05 and true_segment
    return row


if __name__ == "__main__":
    for record in experiment(requests_only=True):
        if record["model"] == 16:
            print(json.dumps(check(record), allow_nan=False), flush=True)
