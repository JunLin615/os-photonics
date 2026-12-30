"""Independent drift probes and externally supplied curvature. #1110 comment 8234961100."""
from itertools import product
import json
from jones_timed import setup, trial

if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        data = setup(r, w)
        for args in product((1, 10), (.25, .5, .875), ("affine", "bounded")):
            for row in trial(r, w, data, *args, pilots=True):
                print(json.dumps(row, allow_nan=False), flush=True)
