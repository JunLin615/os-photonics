"""Lower-power repeat for an additive offset. #1110 comment 8234884763."""
import json
from jones_probe import trial

if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        for row in trial(r, w, repeats=True):
            print(json.dumps(row, allow_nan=False), flush=True)
