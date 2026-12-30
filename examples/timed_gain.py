"""Synthetic calibration and timing constraints. #7 comment 8228265485."""
import json
import numpy as np
from os_photonics.timed_gain import infer
from heat_tone import trial, windows

ETA = -.731
SLOPES = (.002, -.002)


def check(row, solver=infer):
    f = row["frequency_Hz"]
    signals = np.array(row["phasor_K"])@np.array([1, 1j])
    u, w = np.polynomial.legendre.leggauss(18)
    for actual, pair in enumerate(signals):
        for kind in ("free", "calibrated", "reversed", "blind"):
            data = [windows(f, row["disks"][actual]["dc_K"][i], z*(1+s*ETA), i, kind == "blind")
                    for i, (z, s) in enumerate(zip(pair, SLOPES))]
            cal = [] if kind == "free" else [
                [abs(s) if kind == "reversed" else s, 1+s*ETA, 1e-5] for s in SLOPES]
            for candidate, prediction in enumerate(row["phasor_K"]):
                channels = [dict(phasor_K=z, frames=frames, slope=s)
                            for z, frames, s in zip(prediction, data, SLOPES)]
                result = solver(frequency_Hz=f, channels=channels, budget=8192, eta=[-1, 1],
                               real=[.95, 1.05], imag=[-.05, .05], calibrations=cal)
                if result["status"] == "witnessed":
                    c = complex(*result["multiplier"])
                    t = result["eta"]
                    assert -1 <= t <= 1 and all(abs(1+s*t-y) <= e for s, y, e in cal)
                    for z, frames, fit, s in zip(signals[candidate], data, result["channels"], SLOPES):
                        for frame, shift in zip(frames, fit["shifts_s"]):
                            start, end, observed, err, limit = frame
                            assert abs(shift) <= limit*(1+1e-12)
                            times = (start+end)/2+shift+u*(end-start)/2
                            y = fit["dc_K"]+w@(z*c*(1+s*t)*np.exp(2j*np.pi*f*times)).real/2
                            assert abs(y-observed) < err
                yield dict(j=row["j"], axis=row["axis"], omega_scaled=row["omega_scaled"],
                           actual=actual, candidate=candidate, kind=kind, **result)


if __name__ == "__main__":
    for j in (1, 3):
        for row in trial(j):
            for result in check(row):
                print(json.dumps(result, allow_nan=False), flush=True)
