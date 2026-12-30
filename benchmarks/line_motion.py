"""Correlated optical and reference motion inside one gate. #1110 comment 8234513444."""
import json
from pathlib import Path
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare, replay

sys.path.insert(0, str(Path(__file__).resolve().parent))
from line_dark import shots


def study():
    rng = np.random.default_rng(61542)
    nodes = np.outer([1., -1.], [-1., 1.])
    reference = np.exp(1j*.2*nodes)
    timing = dict(weight_distance_s=.002, max_rate_rad_s=2., common_quadrature_weights=True)

    def counts(signal):
        return rng.poisson(10+1e10*(1+np.column_stack((signal.real, -signal.real, -signal.imag, signal.imag)))).tolist()

    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    for i, pair in enumerate(json.loads(path.read_text())):
        setup = dict(radius_nm="142.08", models=pair["models"],
                     lines=[dict(wavelength_nm=w, irradiance_W_m2=500) for w in ("531.95", "532.05")])
        basis = prepare(**setup)
        for delta in ((0, 0), (.1, 0), (.3, 0), (.6, 0), (0, -.3)):
            for half in (.02, .2):
                optical = 1j*np.exp(1j*(np.array(delta)[:, None]+half*nodes))
                z = (optical*reference)@[.9, .1]
                pilot = reference@[.89, .11]
                signal = [sum(arb(w)*(arb(str(d))+s*arb(str(half))).cos()
                              for w, s in zip((".9", ".1"), (-sign, sign)))
                          for d, sign in zip(delta, (1, -1))]
                forces = [sum(b*v for (a, b), v in zip(row, signal)) for row in basis]
                motion = dict(signal_width_s=.2, optical_span_rad=2*half,
                              matched_force_weights=True, constant_power_ratio=True)
                for n in (10**10, 5*10**11):
                    for j in range(16):
                        frame = shots(rng, delta, n, j, aligned=True)
                        phase = dict(frame["phase"], timing=timing, counts=counts(z), pilot_counts=counts(pilot))
                        for mode in ("fixed", "average"):
                            data = dict(frame, phase=dict(phase, motion=motion) if mode == "average" else phase)
                            result = replay(basis=basis, **data)
                            covered = "force_N" in result and all(arb(v).contains(x)
                                        for v, x in zip(result["force_N"], forces))
                            phase_ok = "imaginary" in result and all(arb(v).contains(x)
                                        for v, x in zip(result["imaginary"], signal))
                            yield dict(setup=setup, pair=i, delta=delta, half=half, n=n, draw=j, mode=mode,
                                       frame=data, result=result, phase_covered=phase_ok, covered=covered,
                                       truth_N=forces, imaginary=signal)


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study():
            print(json.dumps(record, default=lambda x: x.str(more=True), allow_nan=False))
