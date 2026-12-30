"""Matched current substitutions on two fourfold shells. #1110 comment 8236787364."""
from itertools import product
import json
import numpy as np
from os_photonics.vector_shell import solve
from graded_spatial import fraction
from jones_fourfold_hybrid import (session, voxel, material, background, AXES, BASE, PHASE,
                                   central, phase_bounds, CAP, SHIFT, sidebands)
from jones_multipath import values

CASES = [(BASE, AXES), (dict(BASE, radius_nm=158, wavelength_nm=503), [([1, -2, 2], [2, 1, 0])])]


def prepare(worker, base, axes):
    result = []
    for axis, x in axes:
        z = np.array(axis)/np.linalg.norm(axis)
        u = np.array(x)/np.linalg.norm(x)
        frame = np.stack([u, np.cross(z, u), z])
        for n in (6, 7, 8):
            pair = []
            for profile in (material, background):
                data = {}
                voxel(worker, n, axis, x, 4, -21, radius=base["radius_nm"],
                      wavelength=base["wavelength_nm"], material=profile,
                      fields=data, fields_only=True)
                pair.append(data)
            for key in ("points", "volume", "ijk"):
                np.testing.assert_array_equal(pair[0][key], pair[1][key])
            result.append((axis, x, n, frame, pair))
    return result


def continuum(base, data):
    probes = np.vstack([pair[0]["points"]@frame.T for _, _, _, frame, pair in data])
    refs, gap, fields = [], 0., []
    for i in (0, 1):
        refs.append([])
        fields.append([])
        for profile in (material, background):
            pair = []
            for j, phi in enumerate(PHASE):
                if profile is background and j % 2:
                    continue
                waves = ([[0, 0, 1], [0, 0, -1]], [[1, 0, 0], [0, np.exp(1j*phi), 0]])
                out = solve(**base, shell_index=profile, waves=waves, order=15+2*i,
                            radial=16+2*i, polar=26+4*i, azimuth=53+8*i,
                            probes_nm=probes if j % 2 == 0 else None)
                if profile is material:
                    refs[-1].append(values(out))
                gap = max(gap, abs(out["net_W"]-out["heat_W"]))
                if j % 2 == 0:
                    pair.append(out["electric"])
            fields[-1].append([(pair[0]+pair[1])/2, (pair[0]-pair[1])/2])
    return np.array(refs), gap, np.array(fields)


def projected(data, volume, field):
    p = ((data["index"]**2-1)*volume/(4*np.pi))[None, :, None]*field
    return dict(points=data["points"], direction=data["direction"], plus=p[0], minus=p[1])


def differences(n, pair, radius, wavelength, probes):
    v = np.array([fraction(n, tuple(sorted(abs(np.array(ijk)-(n-1)/2))))
                  for ijk in pair[0]["ijk"]])*(2*radius/n)**3
    np.testing.assert_allclose(v.sum(), 4*np.pi*radius**3/3, rtol=1e-11)
    u = pair[0]["volume"]
    for name, volume in (("independent", v), ("engine", u)):
        rows = []
        for grid in probes:
            data = [projected(a, volume, field) for a, field in zip(pair, grid)]
            rows.extend(sidebands(*data, wavelength, winding=4)[0])
        yield name, np.array(rows)
    currents = [projected(a, u, a["interior"]) for a in pair]
    yield "internal", sidebands(*currents, wavelength, winding=4)[0]
    yield "dipole", sidebands(*pair, wavelength, winding=4)[0]


def components(n, pair, radius, wavelength, probes):
    """Swap the two complex sources before projection at fixed engine volumes."""
    full, bg = pair
    eps, eps0 = full["index"]**2, bg["index"]**2
    volume = full["volume"]/(4*np.pi)
    direct = volume*(eps-eps0)
    redistribution = volume*(eps-1)
    zero = np.zeros_like(full["plus"])
    empty = dict(full, plus=zero, minus=zero)
    for name, first, second in (("voxel", False, False), ("material", True, False),
                                ("redistribution", False, True), ("both", True, True)):
        rows = []
        for e, e0 in probes if first or second else probes[-1:]:
            source = e0 if first else bg["interior"]
            change = e-e0 if second else full["interior"]-bg["interior"]
            p = direct[:, None]*source+redistribution[:, None]*change
            delta = dict(full, plus=p[0], minus=p[1])
            rows.extend(sidebands(delta, empty, wavelength, winding=4)[0])
        yield name, np.array(rows)


def trial(base, data, centers, refs, gap, fields, substitutions=differences):
    start = 0
    radius, wavelength = base["radius_nm"], base["wavelength_nm"]
    for axis, x, n, frame, pair in data:
        end = start+len(pair[0]["points"])
        probes = fields[..., start:end, :]@frame
        start = end
        cases = {name: (centers[:, None]+delta).reshape(-1, 4, 4)
                 for name, delta in substitutions(n, pair, radius, wavelength, probes)}
        for phi, width in product((np.pi/2, 0, np.pi), (.04, .4)):
            coarse, ref = [phase_bounds(a, phi, width) for a in refs]
            last = ref
            endpoints = {}
            for name, rows in cases.items():
                windows = np.array([phase_bounds(a, phi, width) for a in rows])
                pred = windows[-1]
                shift = np.maximum(abs(coarse-ref), np.ptp(windows, axis=0)).max(axis=0)
                resolved = (shift <= SHIFT) & (gap <= SHIFT[2])
                error = pred-ref
                passed = resolved & np.all((abs(error) <= CAP) &
                                           (abs(error) <= .05*abs(ref)), axis=0)

                def sign(v):
                    return np.where(v[0] > SHIFT, 1, np.where(v[1] < -SHIFT, -1, 0))

                endpoints[name] = pred
                extra = {}
                if name == "both":
                    extra["interaction"] = (pred-endpoints["material"]-endpoints["redistribution"]
                                            +endpoints["voxel"]).tolist()
                yield dict(**extra, radius_nm=radius, wavelength_nm=wavelength, axis=axis,
                           transverse=x, n=n, center_rad=phi, half_width_rad=width,
                           method=name, keys=["Fz_N", "Tz_Nm", "net_W", "other_W"],
                           ref=ref.tolist(), pred=pred.tolist(), residual=error.tolist(),
                           increment=(pred-last).tolist(), heat_gap_W=float(gap),
                           ref_sign=sign(ref).tolist(), pred_sign=np.where(resolved, sign(pred), 0).tolist(),
                           shift=shift.tolist(), resolved=resolved.tolist(), passed=passed.tolist())
                last = pred


if __name__ == "__main__":
    with session() as worker:
        for base, axes in CASES:
            data = prepare(worker, base, axes)
            centers, continuum_data = central(base), continuum(base, data)
            for method in (differences, components):
                for item in trial(base, data, centers, *continuum_data, substitutions=method):
                    print(json.dumps(item, allow_nan=False), flush=True)
