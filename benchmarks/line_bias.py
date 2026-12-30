"""Unequal quadrature backgrounds. #1110 comment 8232936479."""
from pathlib import Path
import json
import sys
import numpy as np
from flint import arb, ctx
sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_gain_gates import study


def frames():
    rng = np.random.default_rng(61541)

    def shots(u, fraction, direction):
        phases = np.outer([1., -1.], [-.2, .2])
        wave = u[:, None]*np.exp(1j*phases)
        means = 1e10*abs(wave.conj()[:, :, None]+[1, -1, 1j, -1j])**2/2
        nominal = np.einsum("ijk,j->ik", means, [fraction, 1-fraction])
        pattern = direction*np.array([1, -1, -1, 1])
        dark = 1e10*(.022+.02*pattern)
        light = nominal*(1+.002*pattern)+dark
        return rng.poisson(light).tolist(), rng.poisson(10*dark, (2, 4)).tolist()

    def variants(frame, power, sign, epochs, delta):
        fit = dict(before=epochs[0], after=epochs[1], curvature_s2="4e-6",
                   balanced=True, proportional=True, support_s=[".101"]*3,
                   centroid_offset_s=[0, "-.08", 0], centroid_error_s=[".002"]*3)
        settings = dict(power, calibration=fit, efficiency_error="1.5e-5")
        signal, dark = shots(1j*np.exp(1j*np.array(delta)), .9, 1)
        pilot, blank = shots(np.ones(2), .89, -1)
        timing = dict(weight_distance_s=.002, common_quadrature_weights=True, max_rate_rad_s=2.)
        phase = dict(frame["phase"], counts=signal, pilot_counts=pilot, timing=timing)
        yield f"{sign}/naive", dict(frame, power=settings, phase=phase)
        for e in (.002, .01):
            backgrounds = {k: dict(dark_counts=v, dark_duration_ratio=10,
                                   stable_dark=True, efficiency_error=e)
                           for k, v in (("signal", dark), ("pilot", blank))}
            corrected = dict(phase, equal_dark=False, backgrounds=backgrounds)
            yield f"{sign}/{e}", dict(frame, power=settings, phase=corrected)

    for row in study(translation=True, skew=True, variants=variants):
        imag = row["result"].get("imaginary", [])
        row["phase_covered"] = len(imag) == 2 and all(arb(v).contains(arb(str(d)).cos())
                                                     for v, d in zip(imag, row["delta"]))
        yield row


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in frames():
            print(json.dumps(row, allow_nan=False))
