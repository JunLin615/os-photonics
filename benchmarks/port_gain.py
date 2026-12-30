"""Multiplicative gain and additive baseline drift. #7 comment 8226432862."""
import json
import numpy as np
from os_photonics.port_counts import infer
from shell_focus import LIGHT
from spatial_counts import trials


def experiment(requests_only=False):
    slopes = np.arange(1, 5)*.0005
    gains = 1-.75*slopes
    for key, end, case, temp, objective, heat in trials(seed=16478, gains=gains):
        if key[-1] != "common":
            continue
        indices = [0, 1, 3]
        obs = dict(case["objective"], interval=[temp-.002, temp+.002])
        for model in ("ignored", "true", 1, 4, 16):
            signals = []
            for i in indices:
                row = case["signals"][i]
                if model == "true":
                    row = dict(row, coefficients=(gains[i]*np.array(row["coefficients"])).tolist())
                signals.append(row)
            request = dict(case, signals=signals, observations=[obs], objective=objective,
                           drift=[case["drift"][i] for i in indices], alpha=.05*5/6, steps=24)
            if isinstance(model, int):
                request.update(gain_slopes=slopes[indices].tolist(), segments=model)
            if requests_only:
                yield dict(key=key[:3], end=end, model=model, request=request)
                continue
            result = infer(**request)
            record = dict(key=key[:3], end=end, model=model, request=request, heat_W=heat, result=result)
            if "interval" in result:
                lo, hi = np.array(result["interval"])*LIGHT["power_W"]
                record.update(width_W=hi-lo, covered=bool(lo <= heat <= hi),
                              passed=bool(lo <= heat <= hi and hi-lo <= 1e-9))
            yield record


if __name__ == "__main__":
    for row in experiment():
        print(json.dumps(row, allow_nan=False), flush=True)
