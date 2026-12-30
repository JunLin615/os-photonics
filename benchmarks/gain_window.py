"""Calibrate off-grid drift with state-independent frames. #7 comment 8227274258."""
import json
from group_gain import experiment

if __name__ == "__main__":
    for calibrate in (True, False):
        for row in experiment(-.731, calibrate, ("calibrated", "reversed")):
            print(json.dumps(dict(restrict=calibrate, **row), allow_nan=False), flush=True)
