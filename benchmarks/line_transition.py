"""Limited photon budget and finite spectral transitions. #1110 comment 8233289242."""
from decimal import Decimal
from pathlib import Path
import json
import sys
from flint import arb, ctx
import numpy as np
from os_photonics.line_monitor import replay
sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_conditional import integrate
from line_cubic import rows


def compare():
    rng = np.random.default_rng(61543)
    dark = np.array([23., 31.])
    cache = {}
    for row in rows(include_basis=True):
        basis = row.pop("basis")
        s, x, p = (float(arb(row[k])) for k in ("s", "x", "p"))
        t = np.array([s, x])
        assert np.min(abs(t)) >= .23

        def shot(values):
            mean = np.array([p, 1-p])@values
            light = dark+row["n"]*np.array([1+mean, 1-mean])/4
            return dict(counts=rng.poisson(light).tolist(), dark_counts=rng.poisson(10*dark).tolist())

        if row["error"] == 0:
            common = {k: shot(y) for k, y in zip(("linear", "quadratic", "cubic"),
                                                 (t, 2*t*t-1, t**3))}
            additions = {r: {k: shot(t**j*np.clip(t/r, -1, 1))
                             for j, k in enumerate(("sign", "absolute", "signed_second"))}
                         for r in (.2, .25, .4)}

        def channels(data):
            return {k: dict(row["frame"]["linear"], **v) for k, v in data.items()}

        for bias in (".05", "-.05"):
            key = row["pair"], row["dispersion"], row["s"], bias
            if key not in cache:
                cache[key] = integrate(row, basis, bias)
            truth = cache[key]
            signs = [1 if v > arb("1e-28") else -1 if v < -arb("1e-28") else 0 for v in truth]
            bias_range = [str(Decimal(bias)+Decimal(d)) for d in ("-.001", ".001")]
            for width, shots in additions.items():
                for name, gap in (("unknown", 0), ("gap", .23), ("ignored", None)):
                    transition = None if gap is None else dict(half_width=width, gap=gap)
                    frame = dict(row["frame"], **channels(common), sides=channels(shots),
                                 bias_range=bias_range, mixing_range=[".25"]*2, transition=transition)
                    out = replay(basis=basis, **frame)
                    limits = out["limits"]
                    side_means = [p*s+(1-p)*np.sign(x)*abs(x)**j for j in (0, 2)]
                    side_means.insert(1, p+(1-p)*abs(x))
                    moments = "sides" in limits and all(
                        limits["sides"][k][0] <= v <= limits["sides"][k][1]
                        for k, v in zip(shots, side_means))
                    covered = "force_N" in out and all(arb(v).contains(y)
                                                        for v, y in zip(out["force_N"], truth))
                    yield dict(row, frame=frame, result=out, mode=name, width=width, bias=bias,
                               target_N=truth, target_covered=covered, target_signs=signs,
                               sides_covered=bool(moments))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in compare():
            print(json.dumps(row, default=lambda x: x.str(more=True)), flush=True)
