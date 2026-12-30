"""Synchronous pilot counts. #1110 comment 8229562314."""
import json
import numpy as np
from flint import ctx
from os_photonics.probe_counts import pilot
from shot_probes import simulate, study


def draw(rng, field, photons):
    means = 10+photons*abs(field.conj()[:, None]+[1, -1, 1j, -1j])**2/2
    return rng.poisson(means).tolist()


def rows():
    science, stationary, drifting = map(np.random.default_rng, (71043, 80122, 80123))
    for wave, basis in ((532, 532), (488, 532), (488, 488)):
        for band in ((0, 30), (30, 60), (60, 120), (120, 180)):
            shots = list(simulate(basis, band, science))
            target = shots[0][3]
            for photons, _, original, *_ in shots[1::2]:
                for offset, rng in ((0., stationary), (.001, drifting)):
                    rotation = np.exp(1j*offset*(-1.)**np.arange(len(target)))
                    counts = draw(rng, target*rotation, photons) if offset else original
                    for exposure in (10**10, 10**12, 10**14):
                        monitor = draw(rng, rotation, exposure)
                        for phase in (0., 1e-5):
                            fit = pilot(counts=counts, photons=photons, pilot_counts=monitor,
                                        pilot_photons=exposure, alpha=.005, differential_rad=phase)
                            if fit["status"] != "outer_bound":
                                raise ArithmeticError(fit["status"])
                            center, errors = np.asarray(fit["centers"]), np.asarray(fit["errors"])
                            covered = bool(np.all(abs(center-target) <= errors))
                            data = photons, phase, counts, center, errors, covered
                            for order in (8, 10):
                                for item in study(wave, basis, band, order, data):
                                    yield dict(item, pilot_counts=monitor, pilot_photons=exposure,
                                               offset=offset, pilot_half_rad=fit["pilot_half_rad"])


if __name__ == "__main__":
    with ctx.workprec(192):
        for row in rows():
            print(json.dumps(row, allow_nan=False), flush=True)
