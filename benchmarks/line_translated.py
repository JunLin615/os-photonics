"""Identical translated gates versus distorted signal. #1110 comment 8232642358."""
from pathlib import Path
import json
import sys
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_gain_gates import study


if __name__ == "__main__":
    with ctx.workprec(224):
        for skew in (False, True):
            for row in study(translation=True, skew=skew):
                print(json.dumps(dict(skew=skew, **row), allow_nan=False))
