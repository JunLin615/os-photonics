"""Fixed alternatives for fresh exposures. #1110 comment 8234101635."""
import json
import sys
from os_photonics.line_likelihood import paired_test


def compare(stream):
    for index, row in enumerate(map(json.loads, stream)):
        frame = row["frame"]
        channels = [frame[k] for k in ("linear", "quadratic", "cubic")]
        for j, trial in enumerate(row["shared"]):
            result = paired_test(channels=channels, paired=trial["paired"],
                                 risk=frame["alpha"], repetitions=[1, 2, 4, 16])
            yield dict(index=index, profile=j, reversal=trial["reversal"],
                       bias=row["bias"], nominal=row["n"], **result)


if __name__ == "__main__":
    for row in compare(sys.stdin):
        print(json.dumps(row, allow_nan=False))
