"""Same synthetic two channels under a shared frame trigger. #7 comment 8228753185."""
import json
from os_photonics.paired_time import infer
from timed_gain import trial, check

if __name__ == "__main__":
    for j in (1, 3):
        for row in trial(j):
            for result in check(row, solver=infer):
                print(json.dumps(result, allow_nan=False), flush=True)
