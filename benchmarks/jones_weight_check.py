"""Transfer frozen sideband-floor candidates to full endpoint budgets. #1110 comment 8238285797."""
from itertools import product
import json
import numpy as np
from os_photonics.sideband_forms import roll_floor
from jones_gram import VIEWS, session, rotated, projected, average
from jones_fourfold_grid import BASE, material, central, reference, phase_bounds, CAP, SHIFT


def direct(grids, w, wavelength=BASE["wavelength_nm"]):
    sources = [(p, a*weight, b*weight) for (p, a, b), weight in zip(sum(grids, []), w) if weight]
    return average([(p, a*len(sources), b*len(sources)) for p, a, b in sources], wavelength)[0]


def trial(grids, values, centers, refs, gap):
    matrix = np.array(values)
    for spread in (1., None):
        fit = roll_floor(matrix[-1, :, 3], np.pi, .4, spread=spread, pieces=64, iterations=48)
        w = np.array(fit["weights"])
        yield from check_weights(grids, matrix, centers, refs, gap, w, BASE["wavelength_nm"],
                                 spread=spread)


def check_weights(grids, matrix, centers, refs, gap, w, wavelength, **labels):
    delta = w@matrix@w
    check = abs(direct(grids, w, wavelength)-delta).max(axis=(0, 1))
    np.testing.assert_array_less(check, 1e-6*SHIFT)
    variations = [delta]
    mass = []
    for parity in (0, 1):
        sub = w*(np.arange(len(w)) % 2 == parity)
        mass.append(float(sub.sum()))
        if mass[-1] > 0:
            sub /= mass[-1]
            variations.append(sub@matrix@sub)
        else:
            variations.append(None)
    for phi, width in product((np.pi/2, 0, np.pi, -np.pi/2, np.pi/4), (.04, .4)):
        low, ref = [phase_bounds(row, phi, width) for row in refs]
        ranges, shifts, statuses = [], [], []
        for variant in variations:
            if variant is None or len(shifts) > len(ranges):
                shifts.append(None)
                statuses.append([False]*4)
                continue
            combined = (centers[:, None]+variant).reshape(-1, 4, 4)
            ranges.append(np.array([phase_bounds(row, phi, width) for row in combined]))
            shift = np.maximum(abs(low-ref), np.ptp(np.vstack(ranges), axis=0)).max(axis=0)
            shifts.append(shift.tolist())
            statuses.append(((shift <= SHIFT) & (gap <= SHIFT[2])).tolist())
        pred = ranges[0][-1]
        residual = pred-ref
        accurate = np.all((abs(residual) <= CAP) & (abs(residual) <= .05*abs(ref)), axis=0)

        def sign(a):
            return np.where(a[0] > SHIFT, 1, np.where(a[1] < -SHIFT, -1, 0))

        yield dict(**labels, weights=w.tolist(), parity_mass=mass, check=check.tolist(),
                   keys=["Fz_N", "Tz_Nm", "net_W", "other_W"], center_rad=phi,
                   half_width_rad=width, held=phi in (-np.pi/2, np.pi/4), heat_gap_W=float(gap),
                   ref=ref.tolist(), pred=pred.tolist(), residual=residual.tolist(),
                   ref_sign=sign(ref).tolist(), pred_sign=np.where(statuses, sign(pred), 0).tolist(),
                   stages=["quadrature", "add_even", "add_odd"], shifts=shifts,
                   resolved=statuses, passed=(np.array(statuses) & accurate).tolist())


if __name__ == "__main__":
    with session() as worker:
        data = [[rotated(worker, axis, x, period*j/16) for j in range(16)]
                for axis, x, period in VIEWS]
    for item in trial(data, projected(data), central(), *reference(BASE, material, start=1)):
        print(json.dumps(item, allow_nan=False), flush=True)
