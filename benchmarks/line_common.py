"""Integrated phase and power on distorted gates. #1110 comment 8232885171."""
from pathlib import Path
import json
import sys
import numpy as np
from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_gain_gates import study


def common():
    rng = np.random.default_rng(61540)

    def variants(frame, power, sign, epochs, delta):
        fit = dict(before=epochs[0], after=epochs[1], curvature_s2="4e-6",
                   balanced=True, proportional=True, support_s=[".101"]*3,
                   centroid_offset_s=[0, "-.08", 0], centroid_error_s=[".002"]*3)
        settings = dict(power, calibration=fit, efficiency_error="1.5e-5")

        def shot(u, fraction):
            phases = np.outer([1., -1.], [-.2, .2])
            wave = u[:, None]*np.exp(1j*phases)
            means = 10+1e10*abs(wave.conj()[:, :, None]+[1, -1, 1j, -1j])**2/2
            return rng.poisson(np.einsum("ijk,j->ik", means, [fraction, 1-fraction])).tolist()

        signal = shot(1j*np.exp(1j*np.array(delta)), .9)
        for fraction, distance in ((.9, 0.), (.89, .002), (.5, .08)):
            counts = shot(np.ones(2), fraction)
            phase = dict(frame["phase"], counts=signal, pilot_counts=counts)
            support = dict(signal_half_s=.1, pilot_half_s=.1, midpoint_lag_s=0., max_rate_rad_s=2.)
            bounds = dict(weight_distance_s=distance, common_quadrature_weights=True, max_rate_rad_s=2.)
            for name, timing in (("support", support), ("distance", bounds),
                                 ("matched", dict(bounds, weight_distance_s=0.))):
                yield f"{sign}/{fraction}/{name}", dict(frame, power=settings,
                                                         phase=dict(phase, timing=timing))

    for row in study(translation=True, skew=True, variants=variants):
        imag = row["result"].get("imaginary", [])
        row["phase_covered"] = len(imag) == 2 and all(arb(v).contains(arb(str(d)).cos())
                                                     for v, d in zip(imag, row["delta"]))
        yield row


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in common():
            print(json.dumps(row, allow_nan=False))
