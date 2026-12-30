"""Raw moment monitoring of weak opposite forces. #1110 comment 8231996748."""
from pathlib import Path
import json
from flint import arb, ctx
import numpy as np
from os_photonics.line_monitor import prepare, replay
from os_photonics.line_band import _value_slope


def frames():
    rng = np.random.default_rng(61532)
    dark = np.array([23., 31.])
    for t, p in ((["-.36", ".36"], arb(".5")), (["-.4", ".4"], arb(".5")),
                 (["1", "-.24"], arb(".236")/arb("1.24"))):
        x, y = map(arb, t)
        mean, second = p*x+(1-p)*y, p*x*x+(1-p)*y*y
        for n in (10**6, 10**9):
            for j in range(16):
                counts = []
                for fraction in ((1+float(mean))/2, float(second)):
                    light = rng.poisson(dark+n*np.array([fraction, 1-fraction])).tolist()
                    blank = rng.poisson(10*dark).tolist()
                    counts.append(dict(counts=light, dark_counts=blank))
                for e in (0., .001):
                    channels = [dict(c, dark_duration_ratio=10, efficiency_error=e,
                                     red_gain=[1-e, 1+e], split_error=e/10, stationary=True,
                                     stable_dark=True, linear_poisson=True, unsaturated=True,
                                     power_response=True) for c in counts]
                    frame = dict(source="synthetic power moments", kind="synthetic", alpha=.005,
                                 same_spectrum=True, calibrated_support=True, linear=channels[0],
                                 quadratic=channels[1], floor_N="1e-28")
                    yield dict(lines=t, weight=p, mean=mean, second=second, n=n, draw=j, error=e,
                               frame=frame)


def rows():
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    for i, pair in enumerate(json.loads(path.read_text())):
        for dispersion in (False, True):
            band = dict(pair["light"], half_nm=".05", disk_nm=".3", count=16,
                        core_per_nm=["-.0001", ".00001"] if dispersion else [0, 0],
                        edge_per_nm=["-.00015", "-.00001"] if dispersion else [0, 0],
                        offset_rad=".1", slopes_rad_nm=[6])
            del band["counter"]
            setup = dict(models=pair["models"], band=band)
            basis = prepare(**setup)
            for row in frames():
                result = replay(basis=basis, **row["frame"])
                p = row["weight"]
                truth = []
                for model in basis:
                    a, b = [_value_slope(model["coefficients_N"], arb(t))[0] for t in row["lines"]]
                    truth.append(p*a+(1-p)*b+arb(0, model["remainder_N"]))
                assert all(abs(v) > arb("1e-28") for v in truth)
                limits = result["limits"]
                lo, hi = limits["normalized_mean"]
                covered = (lo <= row["mean"] <= hi and row["second"] <= limits["rms_limit"]**2)
                yield dict(row, pair=i, dispersion=dispersion, setup=setup, result=result,
                           truth_N=truth, truth=[1 if v > 0 else -1 for v in truth],
                           covered=bool(covered), force_covered=all(arb(v).contains(t)
                               for v, t in zip(result["force_N"], truth)))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
