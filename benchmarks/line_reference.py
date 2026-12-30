"""Repeated reference ratios and an unbalanced control. #1110 comment 8232365579."""
from pathlib import Path
import sys
import json
import numpy as np
from flint import ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_dark import rows


def study(swap=None):
    rng = np.random.default_rng(61534)
    for aligned in (False, True):
        def modes(frame, n):
            power = dict(frame["power"], efficiency_error="1e-5", contrast=True)
            if swap is None:
                yield "prior", dict(frame, power=power)
            background = n*np.array([[2, 3], [2, 3] if aligned else [3, 2]])*1e-4
            for error in ([0., 1e-5] if aligned else [0.]):
                signal = 5e11*np.array([[1, 1.000001], [1, .999999]])*[1, 1+error]
                light = rng.poisson(signal+background, (16, 2, 2)).tolist()
                dark = rng.poisson(background, (16, 2, 2)).tolist()
                if swap is not None:
                    if error:
                        yield from swap(frame, power, background, light, dark)
                    continue
                for count in (1, 16):
                    for mode in (["ignored", "bounded"] if error else ["balanced"]):
                        ref = dict(stable_gain=True, counts=light[:count], dark_counts=dark[:count],
                                   ratio_error="1e-5" if mode == "bounded" else 0)
                        yield mode+str(count), dict(frame, power=dict(power, reference=ref))

        for row in rows(aligned, modes, with_level=True):
            yield dict(aligned=aligned, **row)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study():
            print(json.dumps(row, allow_nan=False))
