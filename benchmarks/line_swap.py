"""Reference interchange with a nonreciprocal holdout. #1110 comment 8232417032."""
from pathlib import Path
import sys
import json
import numpy as np
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_reference import study


def rows():
    rng = np.random.default_rng(61535)

    def swap(frame, power, background, light, dark):
        for drift in (0., 2e-5):
            signal = 5e11*np.array([[1, 1.000001], [1, .999999]])*[1.00001, 1+drift]
            swapped = rng.poisson(signal+background, (8, 2, 2)).tolist()
            blank = rng.poisson(background, (8, 2, 2)).tolist()
            for count in (1, 8):
                for mode in (["ignored", "bounded"] if drift else ["exact"]):
                    ref = dict(stable_gain=True, counts=light[:count], dark_counts=dark[:count],
                               swapped_counts=swapped[:count], swapped_dark_counts=blank[:count],
                               reciprocity_error="2e-5" if mode == "bounded" else 0)
                    yield mode+str(count), dict(frame, power=dict(power, reference=ref))

    yield from study(swap)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, allow_nan=False))
