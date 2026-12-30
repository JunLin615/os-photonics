"""Raw dark frames and pilot lag. #1110 comment 8231703660."""
import json
from pathlib import Path
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare, replay


def shots(rng, delta, n, j, aligned=False):
    def quadratures(signal):
        means = 10+10**10*abs(signal.conj()[:, None]+[1, -1, 1j, -1j])**2/2
        return rng.poisson(means).tolist()

    sign = np.array([1., -1.])
    common = np.exp(1j*.001*sign)
    port = 1j*common*np.exp(1j*np.array(delta))
    monitor = common*np.exp(1j*.001*sign*(-1)**j)
    background = n*np.array([[2, 3], [3, 2]])*1e-4
    if aligned:
        background[1] = background[0]
    means = n*np.array([[1, 1.000001], [1, .999999]])+background
    power = dict(counts=rng.poisson(means).tolist(), dark_counts=rng.poisson(background).tolist(),
                 efficiency_error="1e-6", stable_dark=True, equal_exposure=True,
                 independent_poisson=True, simultaneous=True, unsaturated=True, power_calibrated=True)
    timing = dict(signal_half_s=0, pilot_half_s=0, midpoint_lag_s=.0005, max_rate_rad_s=2.)
    phase = dict(counts=quadratures(port), photons=10**10, pilot_counts=quadratures(monitor),
                 pilot_photons=10**10, differential_rad=0., unit=True, matched_phase=True,
                 timing=timing, balanced=True, poisson=True, unsaturated=True, equal_dark=True)
    return dict(kind="synthetic", source="two lines with shuttered repeats", power=power,
                phase=phase, alpha=.005, floor_N="1e-28", unit_projection=True)


def variants(frame):
    yield "joint", frame
    yield "wide", dict(frame, power=dict(frame["power"], efficiency_error="1e-5"))
    yield "disk", dict(frame, unit_projection=False)
    phase = dict(frame["phase"], synchronous=True)
    del phase["timing"]
    power = dict(frame["power"], zero_dark=True, relative_gain=[".999999", "1.000001"])
    for key in ("dark_counts", "equal_exposure", "stable_dark", "efficiency_error"):
        del power[key]
    yield "naive", dict(frame, phase=phase, power=power)


def rows(aligned=False, modes=variants, with_level=False, with_delta=False):
    path = Path(__file__).resolve().parents[1]/"examples/isopower.json"
    rng = np.random.default_rng(61531 if aligned else 61530)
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
                    shot = shots(rng, delta, n, j, aligned)
                    if with_delta:
                        options = modes(shot, n, delta)
                    else:
                        options = modes(shot, n) if with_level else modes(shot)
                    for mode, frame in options:
                        out = replay(basis=basis, **frame)
                        covered = "force_N" in out and all(
                            arb(x).contains(y) for x, y in zip(out["force_N"], truth))
                        yield dict(pair=i, delta=delta, truth=signs, truth_N=list(map(str, truth)),
                                   n=n, draw=j, mode=mode, setup=setup, frame=frame, result=out,
                                   covered=covered, ratios_covered="power_ratio" in out and all(arb(p).contains(1)
                                       for p in out["power_ratio"]))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in rows():
            print(json.dumps(row, allow_nan=False))
