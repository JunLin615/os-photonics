"""Direct timing witnesses for #7 comment 8227295580. Same synthetic cases as heat_tone."""
import json
import numpy as np
from os_photonics.heat_windows import infer
from heat_tone import trial, windows


def check(row):
    f = row["frequency_Hz"]
    signals = np.array(row["phasor_K"])@np.array([1, 1j])
    for actual, pair in enumerate(signals):
        for blind, fixed in ((False, False), (False, True), (True, False)):
            data = [windows(f, row["disks"][actual]["dc_K"][i], z, i, blind) for i, z in enumerate(pair)]
            for candidate, prediction in enumerate(row["phasor_K"]):
                channels = [dict(phasor_K=z, frames=frames) for z, frames in zip(prediction, data)]
                result = infer(frequency_Hz=f, channels=channels, budget=4096,
                               real=[1, 1] if fixed else [.95, 1.05],
                               imag=[0, 0] if fixed else [-.05, .05])
                if result["status"] == "witnessed":
                    scale = complex(*result["multiplier"])
                    u, w = np.polynomial.legendre.leggauss(18)
                    for z, frames, fit in zip(signals[candidate], data, result["channels"]):
                        for frame, shift in zip(frames, fit["shifts_s"]):
                            start, end, observed, err, limit = frame
                            assert abs(shift) <= limit*(1+1e-12)
                            t = (start+end)/2+shift+u*(end-start)/2
                            y = fit["dc_K"]+w@(z*scale*np.exp(2j*np.pi*f*t)).real/2
                            assert abs(y-observed) < err
                yield dict(j=row["j"], axis=row["axis"], omega_scaled=row["omega_scaled"],
                           actual=actual, candidate=candidate, blind=blind, fixed=fixed, **result)


if __name__ == "__main__":
    for j in (1, 3):
        for row in trial(j):
            for result in check(row):
                print(json.dumps(result, allow_nan=False), flush=True)
