"""Pairwise shared phase checks. #1110 comment 8234387744."""
import json
import sys
from os_photonics.jones_invariant import cross_screen
from jones_invariant import trial

if __name__ == "__main__":
    for line in sys.stdin:
        print(json.dumps(trial(json.loads(line), cross_screen, "cross"), allow_nan=False))
