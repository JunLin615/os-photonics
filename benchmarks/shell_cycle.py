"""Phase cycling on the single winding. #1110 comment 8226394802."""
import json
import numpy as np
from os_photonics import session
from os_photonics.shell_profile import perturbation, response
from os_photonics.vector_shell import solve
from shell_interference import geometry
from shell_mixed import study
from angular_shell import grid, M
from graded_contrast import uniform
from graded_spectrum import radiation
from graded_spatial import score, SHIFT, CAP
from vector_shell import BASE, COARSE, N, R


def project_winding(fields, sign):
    # Axes: polar, azimuth, four phases, two derivative steps, polarization.
    n = fields.shape[1]
    coeff = np.fft.fft2(fields, axes=(1, 2))/(4*n)
    out = np.zeros_like(coeff[:, :, 0])
    for k in (2, 3, 4):
        m = 1+sign*k
        out[:, m] = coeff[:, m, k % 4]
    return np.fft.ifft(out, axis=1)*n


def cycle(record, phases, bg, slopes, sign):
    d, p = phases[0][:2]
    target = np.array(record["ref_modes_W"])
    ref = np.array(record["ref"])
    moments = np.column_stack([args[3][:, 6:] for args in phases])

    def evaluate(count):
        def transform(k):
            return np.exp(-1j*k@p.T)@moments, None

        def project(ext, fields):
            polar, azimuth = fields.shape[:2]
            return np.zeros((2, 2)), project_winding(fields.reshape(polar, azimuth, 4, 2, 2), sign)

        y, power, _ = radiation(transform, count, bg[count], project=project,
                                added=d*slopes[count][sign][:, :, None, :])
        return y, np.pad(power, ((0, 0), (20-count, 20-count)))

    a, b = evaluate(12)
    y, power = evaluate(20)
    err = abs(power[0]-target)
    row = score(y[0], y[0]-a[0], power[0].tolist(), None, ref)
    step = abs(power[1]-power[0]).sum()
    angular = abs(b[0]-power[0]).sum()
    rel = err[M != 1].sum()/ref[3]
    resolved = (row["resolved"] and np.all(abs(y[1]-y[0]) <= SHIFT)
                and max(step, angular) <= SHIFT[3])
    row.update(mode_l1_W=err.sum(), other_relative_l1=rel, step_l1_W=step, mode_shift_W=angular,
               resolved=bool(resolved), joint=bool(resolved and row["joint"]
                                                  and err.sum() <= CAP[3] and rel <= .05))
    return row


def run(worker, sources, bg, sign):
    terms = [(1, 17, 1), (1, 107, sign*1j)]
    contrasts = (.003, .006)

    def index(p, d, _):
        return N+d*perturbation(p, terms)

    slopes = {}
    for count in bg:
        m, _, _, _, f = response(**BASE, terms=terms, radial=10, polar=12, azimuth=21, outgoing=count)
        phi = 2*np.pi*np.arange(2*count+1)/(2*count+1)
        slopes[count] = {sign: np.einsum("amp,tm->atp", f, np.exp(1j*np.outer(phi, m)))}
    low = {d: solve(**BASE, **COARSE, irradiance_W_m2=1000,
                    shell_index=lambda p: index(p, d, sign))["power_W"] for d in contrasts}
    base = low[.003][9]
    controls = study(worker, sources, bg, 1, sign, custom=(index, slopes), contrasts=contrasts)
    for axis, n, frame, *_ in sources:
        data = []
        for phase in (1, 1j, -1, -1j):
            def rotated(p, d, j):
                return index(p, d*phase, j)

            data.append(list(grid(worker, n, axis, frame[0], sign, rotated, contrasts=contrasts)))
        for phases in zip(*data):
            row = next(controls)
            assert row["axis"] == axis and row["n"] == n and row["d"] == phases[0][0]
            rows = row["rows"]
            rows["cycle"] = cycle(row, phases, bg, slopes, sign)
            m = 1+sign*np.arange(1, 4)
            target = np.array(row["ref_modes_W"])[20+m]
            sensitivity = abs(low[row["d"]][8+m]/target-1)
            for entry in rows.values():
                power = np.array(entry["mode_W"])
                err = abs(power[20+m]/target-1)
                forbidden = power[sign*(M-1) < 0].sum()
                delta = power[21]-base
                entry.update(forbidden_W=forbidden, carrier_delta_W=delta,
                             selected=bool(entry["resolved"] and forbidden <= 1e-24 and abs(delta) <= 1e-18),
                             errors=err.tolist(), orders_pass=((err <= .05) & (sensitivity <= .005)
                                                              & entry["resolved"]).tolist())
            yield dict(**row, reference_relative=sensitivity.tolist())


if __name__ == "__main__":
    with session() as worker:
        sources = list(geometry(worker))
        bg = {i: uniform(worker, i) for i in (12, 20)}
        for sign in (-1, 1):
            for row in run(worker, sources, bg, sign):
                print(json.dumps(row, allow_nan=False), flush=True)
