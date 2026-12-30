"""Common drift against independent envelopes and omission. #7 comment 8225764111."""
import json
import numpy as np
from port_counts import trials
from os_photonics.port_counts import infer


def run():
    drift = np.arange(1, 5)*5e-5
    offsets = .8*drift+np.array([1, -1, 1, -1])*5e-7
    for case, heat in trials(seed=81526, offsets=offsets):
        heat = float(heat)
        for model in ("common", "independent", "ignored"):
            widths = drift if model == "independent" else np.zeros(4)
            signals = [dict(s, error=s["error"]+1e-6+w) for s, w in zip(case["signals"], widths)]
            request = dict(case, signals=signals, drift=drift.tolist() if model == "common" else None)
            out = infer(**request)
            report = dict(model=model, target=heat, request=request, result=out)
            if out["status"] == "bounded":
                lo, hi = out["interval"]
                report.update(width=hi-lo, covered=lo <= heat <= hi,
                              passed=lo <= heat <= hi and hi-lo <= 1e-6)
            yield report


if __name__ == "__main__":
    for record in run():
        print(json.dumps(record, allow_nan=False), flush=True)
