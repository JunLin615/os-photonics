"""Counter-winding phase transfer at fixed axial illumination. #1110 comment 8233223584."""
from itertools import product
import json
import numpy as np

from os_photonics.green_jones import basis, illuminate, phase_bounds
from os_photonics.vector_shell import solve, surface_stress
from voxel_jones import R, N, PHASE, LIGHT, SHIFT, CAP

BASE = dict(**LIGHT, core=N, radius_nm=R)
ROT = np.exp(1j*np.deg2rad(21))


def values(a):
    return [a["force_N"][2], a["torque_vector_Nm"][2], a["net_W"],
            a["power_W"][abs(a["m"]) != 1].sum()]


def continuum(plus, minus):
    def index(p):
        r = np.linalg.norm(p, axis=-1)
        u = ROT*(p[..., 0]+1j*p[..., 1])
        return N+.003*(2*r-1)*(plus*u**3+minus*u.conj()**3)

    rows, modes, gaps = [], [], []
    for i, order in enumerate((13, 15)):
        rows.append([])
        modes.append([])
        for phase in PHASE:
            waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phase), 0]])
            out = solve(**BASE, shell_index=index, waves=waves, order=order, radial=14+2*i,
                        polar=22+4*i, azimuth=45+8*i)
            rows[-1].append(values(out))
            modes[-1].append(out["power_W"][abs(out["m"]) == 1])
            gaps.append(abs(out["net_W"]-out["heat_W"]))
    return np.array(rows), np.array(modes), max(gaps)


def stress(beta):
    def harmonic(c):
        return lambda r, u: .003*c*(2*r-1)*(r*np.sqrt(1-u*u))**3

    harmonics = {3: harmonic(ROT**3), -3: harmonic(beta*ROT.conjugate()**3)}
    rows = {1: [], 2: []}
    for i, order in enumerate((10, 12)):
        channels = basis(**BASE, harmonics=harmonics, order=order,
                         degrees=2, radial=24+4*i, polar=22+4*i)
        for degree in rows:
            for scale, count in ((1.6, 24), (2.2, 28)):
                rows[degree].append([])
                for phase in PHASE:
                    a = illuminate(channels=channels, degree=degree,
                                   forward=[1, 0], reverse=[0, np.exp(1j*phase)])
                    a.update(surface_stress(radiation=a["radiation"], surface_nm=scale*R,
                                            polar=count, azimuth=2*count+1, energy=True))
                    rows[degree][-1].append(values(a))
    return rows


def trial(beta, uniform, positive):
    base, state, gap = uniform
    a, _, gap_a = positive
    b, _, gap_b = continuum(0, beta) if beta else uniform
    reference, modes, gap_ref = continuum(1, beta) if beta else positive
    gap = max(gap, gap_a, gap_b, gap_ref)
    green = stress(beta)
    methods = {"separate": a+b-base, "first": green[1], "second": green[2]}
    for center, width in product((np.pi/2, 0, np.pi), (.04, .4)):
        def bound(row):
            return phase_bounds(row, center, width)

        low, ref = map(bound, reference)
        for name, data in methods.items():
            bounds = [bound(r) for r in data]
            pred = bounds[-1]
            sensitivity = [abs(low-ref), abs(bounds[0]-bounds[1])]
            if len(bounds) == 4:
                sensitivity.extend(abs(bounds[i]-bounds[k]) for i, k in ((0, 2), (1, 3), (2, 3)))
            shift = np.max(sensitivity, axis=(0, 1))
            resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
            error = pred-ref
            passed = resolved & np.all((abs(error) <= CAP) &
                                       (abs(error) <= .05*abs(ref)), axis=0)

            def sign(v):
                return np.where(v[0] > SHIFT, 1, np.where(v[1] < -SHIFT, -1, 0))

            yield dict(beta=[beta.real, beta.imag], method=name, center_rad=center,
                       half_width_rad=width, keys=["Fz_N", "Tz_Nm", "net_W", "other_W"],
                       ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
                       ref_sign=sign(ref).tolist(), pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                       heat_gap_W=gap, m1_changes_W=(modes[-1]-state[-1]).tolist(),
                       shift=shift.tolist(), resolved=resolved.tolist(), passed=passed.tolist())


if __name__ == "__main__":
    uniform, positive = continuum(0, 0), continuum(1, 0)
    for beta in (0, .01, .1, 1, 1j, -.2+.3j):
        for row in trial(beta, uniform, positive):
            print(json.dumps(row, allow_nan=False), flush=True)
