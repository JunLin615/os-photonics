"""Threefold dipole sidebands with separate incoming modes. #1110 comment 8234239948."""
import json
import sys
import numpy as np
from os_photonics import session
from os_photonics.cylindrical_recoil import winding_increment
from os_photonics.green_jones import illuminate, mirror_quadratures, phase_bounds, radial_pair_weights
from os_photonics.vector_shell import surface_stress
from jones_radial_pair import PHASE, N, ROT, SHIFT, CAP, generate, values
from voxel_jones import voxel, AXES


def central(base, saved, beta, offset):
    result = {}
    for name, gain in (("hybrid", 1), ("radial", 0)):
        rows = []
        for expansion in saved:
            channels = radial_pair_weights(expansion=expansion,
                                           weights={3: gain, -3: gain*beta, 0: offset})
            rows.extend(center_rows(channels, base["radius_nm"]))
        result[name] = np.array(rows)
    return result


def center_rows(channels, radius_nm):
    """Zero noncentral terms in-place and evaluate two stress surfaces."""
    rows = []
    for ch in channels.values():
        m = np.concatenate([np.arange(-l, l+1) for l in range(1, ch["order"]+1)])
        ch["terms_nm"][:, :, abs(m) != 1] = 0
    for radius, count in ((1.6, 24), (2.2, 28)):
        rows.append([])
        for phi in PHASE:
            a = illuminate(channels=channels, degree=2, forward=[1, 0],
                           reverse=[0, np.exp(1j*phi)])
            a.update(surface_stress(radiation=a["radiation"], energy=True,
                                    surface_nm=radius*radius_nm,
                                    polar=count, azimuth=2*count+1))
            rows[-1].append(values(a))
    return rows


def sidebands(data, bg, wavelength, *, winding=3):
    np.testing.assert_array_equal(data["points"], bg["points"])
    plus = data["plus"]-bg["plus"]
    minus = data["minus"]-bg["minus"]
    ignored = []

    def read(phi, count):
        p = plus+np.exp(1j*phi)*minus
        moments = [dict(center_nm=r, moment_nm3=np.column_stack([v.real, v.imag]))
                   for r, v in zip(data["points"], p)]
        row = winding_increment(difference_moments=moments, direction=data["direction"],
                                wavelength_nm=wavelength, irradiance_W_m2=1000,
                                winding=winding, paired=True, nodes=count, cutoff=count)
        ignored.append(row["omitted_W"])
        return [row[k] for k in ("axial_N", "torque_Nm", "net_W", "other_W")]

    return np.array([[read(phi, c) for phi in PHASE] for c in (12, 20)]), max(ignored)


def trial(run, refs, radius, wavelength, beta, offset, center_modes, axis, x):
    def material(gain):
        def index(p):
            r = np.linalg.norm(p, axis=-1)
            u = ROT*(p[..., 0]+1j*p[..., 1])
            return N+.003*np.maximum(0, 2*r-1)*(offset+gain*(u**3+beta*u.conj()**3))
        return index

    previous = {}
    for n in (6, 7, 8):
        data, bg = {}, {}
        args = dict(radius=radius, wavelength=wavelength)
        voxel(run, n, axis, x, 3, -21, **args, material=material(0), fields=bg, fields_only=True)
        direct, _ = voxel(run, n, axis, x, 3, -21, **args, material=material(1), fields=data)
        delta, omitted = sidebands(data, bg, wavelength)
        # Cross all four central grids and surfaces with both angular grids.
        models = {name: (rows[:, None]+delta).reshape(-1, 4, 4)
                  for name, rows in center_modes.items()}
        models["mirror"] = [mirror_quadratures(row, [-1, 1, 1, 1]) for row in models["hybrid"]]
        models["direct"] = direct
        for row in refs:
            target = np.array(row["ref"])
            center, width = row["center_rad"], row["half_width_rad"]
            for name, grids in models.items():
                bounds = np.array([phase_bounds(g, center, width) for g in grids])
                pred = bounds[-1]
                shift = np.maximum(row["shift"], np.ptp(bounds, axis=0).max(axis=0))
                resolved = (shift <= SHIFT) & (row["heat_gap_W"] <= SHIFT[2])
                error = pred-target
                passed = resolved & np.all((abs(error) <= CAP) &
                                           (abs(error) <= .05*abs(target)), axis=0)
                signs = np.where(pred[0] > SHIFT, 1, np.where(pred[1] < -SHIFT, -1, 0))
                k = name, center, width
                change = abs(pred-previous[k]).max(axis=0).tolist() if k in previous else None
                previous[k] = pred
                yield dict(row, n=n, axis=axis, transverse=x, method=name, pred=pred.tolist(),
                           pred_sign=np.where(resolved, signs, 0).tolist(), residual=error.tolist(),
                           grid_change=change, discarded_sample_peak_W=omitted,
                           shift=shift.tolist(), resolved=resolved.tolist(), passed=passed.tolist())


if __name__ == "__main__":
    rows = [r for r in map(json.loads, sys.stdin) if r["method"] == "coupled"]
    with session() as run:
        for r, w in ((142.08, 532), (161, 488)):
            base = dict(radius_nm=r, wavelength_nm=w, irradiance_W_m2=1000, core=N)
            saved = [generate(base, i) for i in (0, 1)]
            for b, c in ((1j, .5), (-.2+.3j, -.25+.25j)):
                refs = [row for row in rows if row["radius_nm"] == r and row["wavelength_nm"] == w
                        and complex(*row["beta"]) == b and complex(*row["radial"]) == c]
                if len(refs) != 6:
                    raise ValueError("need six windows from jones_radial_pair per case")
                central_rows = central(base, saved, b, c)
                for pair in AXES:
                    for row in trial(run, refs, r, w, b, c, central_rows, *pair):
                        print(json.dumps(row, allow_nan=False), flush=True)
