"""Repeated timing anchors on held divisions. #1110 comment 8235019271."""
from itertools import product
import json
from jones_timed import setup, trial

if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        data = setup(r, w)
        for scale, ratio, n in product((1, 10), (.25, .5, .875), (1, 2, 4, 8, 16)):
            for row in trial(r, w, data, scale, ratio, "bounded", shared=True, segments=n):
                print(json.dumps(dict(row, segments=n), allow_nan=False), flush=True)
