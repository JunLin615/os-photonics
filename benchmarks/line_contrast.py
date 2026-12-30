"""Dark subtraction via a two-arm contrast. #1110 comment 8231820328."""
import json
from pathlib import Path
import sys
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_dark import rows, variants


def modes(frame):
    for mode, case in variants(frame):
        if mode in ("joint", "wide"):
            yield mode, case
            yield mode+"_contrast", dict(case, power=dict(case["power"], contrast=True))
        elif mode == "naive":
            yield mode, case


if __name__ == "__main__":
    with ctx.workprec(224):
        for aligned in (False, True):
            for row in rows(aligned, modes):
                print(json.dumps(dict(aligned=aligned, **row), allow_nan=False))
