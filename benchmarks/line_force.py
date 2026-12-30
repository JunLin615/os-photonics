"""Joint line counts and phase controls. #1110 comment 8231505618."""
import json
from pathlib import Path
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare, replay


def shots(rng, delta, n):
    def quadratures(signal):
        means = 10+10**10*abs(signal.conj()[:, None]+[1, -1, 1j, -1j])**2/2
        return rng.poisson(means).tolist()

    common = np.exp(1j*np.array([.001, -.001]))
    port = 1j*common*np.exp(1j*np.array(delta))
    power = dict(counts=rng.poisson(n, (2, 2)).tolist(), relative_gain=[".999999", "1.000001"],
                 zero_dark=True, independent_poisson=True, simultaneous=True,
                 unsaturated=True, power_calibrated=True)
    phase = dict(counts=quadratures(port), photons=10**10, pilot_counts=quadratures(common),
                 pilot_photons=10**10, differential_rad=0., unit=True, matched_phase=True,
                 synchronous=True, balanced=True, poisson=True, unsaturated=True, equal_dark=True)
    return dict(kind="synthetic", source="two monitored lines", power=power, phase=phase,
                alpha=.005, floor_N="1e-28")


def rows():
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    rng = np.random.default_rng(61529)
    for i, pair in enumerate(json.loads(path.read_text())):
        setup = dict(radius_nm="142.08", models=pair["models"],
                     lines=[dict(wavelength_nm=w, irradiance_W_m2=500) for w in ("531.95", "532.05")])
        basis = prepare(**setup)
        for delta in ((0, 0), (.1, 0), (.3, 0), (.6, 0), (0, -.3)):
            truth = [sum(b*arb(str(d)).cos() for (_, b), d in zip(row, delta)) for row in basis]
            assert all(abs(v) > arb("1e-28") for v in truth)
            signs = [1 if v > 0 else -1 for v in truth]
            for n in (10**10, 5*10**11):
                for j in range(16):
                    frame = shots(rng, delta, n)
                    out = replay(basis=basis, **frame)
                    yield dict(pair=i, delta=delta, truth=signs, n=n, draw=j, setup=setup,
                               frame=frame, result=out)


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, allow_nan=False), flush=True)
