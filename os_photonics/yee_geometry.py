"""Rasterize ordered solid operations into local passive Yee materials."""
from itertools import product
import json
import math

from .yee3d import C, EPS


def _real(x):
    return type(x) in (int, float) and math.isfinite(x)


def _material(m):
    if (set(m)-{"lorentz"} != {"source","valid_nm","epsilon_r","sigma_S_m"}
            or not isinstance(m["source"], str) or not m["source"].strip()
            or len(m["valid_nm"]) != 2 or not all(map(_real, m["valid_nm"]))
            or not 0 < m["valid_nm"][0] <= m["valid_nm"][1]
            or not _real(m["epsilon_r"]) or m["epsilon_r"] < 1
            or not _real(m["sigma_S_m"]) or m["sigma_S_m"] < 0):
        raise ValueError("supply passive material, source and valid vacuum wavelength range")
    for pole in m.get("lorentz", []):
        if (set(pole) != {"omega_rad_s","gamma_s_inv","delta_epsilon"}
                or not all(map(_real, pole.values())) or pole["omega_rad_s"] <= 0
                or pole["gamma_s_inv"] < 0 or pole["delta_epsilon"] <= 0):
            raise ValueError("invalid passive Lorentz pole")


def build(*, shape, pitch_nm, materials, regions, samples=1):
    """Paint rotated boxes, ellipsoids and elliptical cylinders, last hit wins."""
    import numpy as np
    if (len(shape) != 3 or any(type(n) != int or n < 2 for n in shape)
            or not _real(pitch_nm) or pitch_nm <= 0
            or type(samples) != int or samples < 1 or not materials or not regions):
        raise ValueError("require a Yee grid, positive sampling, materials and geometry")
    codes = {}
    for name, m in materials.items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError("use nonempty material names")
        _material(m)
        codes[name] = len(codes)+1

    solids = []
    for region in regions:
        if set(region)-{"rotation"} != {"kind","center_nm","size_nm","material"}:
            raise ValueError("use center_nm, size_nm, kind, material and optional rotation")
        kind, name = region["kind"], region["material"]
        if kind not in ("box","ellipsoid","cylinder") or (name is not None and name not in codes):
            raise ValueError("unknown solid or material")
        center, size, rotation = map(np.asarray, (region["center_nm"], region["size_nm"],
                                                 region.get("rotation", np.eye(3))))
        if (center.shape != (3,) or size.shape != (3,) or rotation.shape != (3,3)
                or any(a.dtype.kind not in "fiu" or not np.isfinite(a).all()
                       for a in (center, size, rotation))
                or np.any(size <= 0) or np.linalg.det(rotation) <= 0
                or not np.allclose(rotation.T@rotation, np.eye(3), atol=1e-12, rtol=0)):
            raise ValueError("use finite xyz centers, positive full widths and proper rotation")
        extent = abs(rotation)@(size/2)
        solids.append((kind, codes.get(name,0), center, size/2, rotation,
                       center-extent, center+extent))

    offsets = (np.indices((samples,)*3).reshape(3,-1).T+.5)/samples
    cells, fractions = [], []
    counts = dict.fromkeys(materials, 0)
    for ijk in product(*map(range, shape)):
        origin = np.array(ijk)*pitch_nm
        labels = None
        for kind, code, center, radii, rotation, lo, hi in solids:
            if (origin >= hi).any() or (origin+pitch_nm <= lo).any():
                continue
            if labels is None:
                labels = np.zeros(len(offsets), dtype=int)
                points = origin+offsets*pitch_nm
            q = (points-center)@rotation/radii
            if kind == "box":
                mask = ((q >= -1) & (q < 1)).all(axis=1)
            elif kind == "cylinder":
                mask = (np.sum(q[:,:2]**2, axis=1) <= 1) & (q[:,2] >= -1) & (q[:,2] < 1)
            else:
                mask = np.sum(q**2, axis=1) <= 1
            labels[mask] = code
        if labels is None or not labels.any():
            continue
        hist = np.bincount(labels, minlength=len(codes)+1)
        parts = {}
        cell = dict(ijk=list(ijk), epsilon_r=1., sigma_S_m=0.)
        for name, code in codes.items():
            if not hist[code]:
                continue
            counts[name] += int(hist[code])
            f = parts[name] = int(hist[code])/len(offsets)
            m = materials[name]
            cell["epsilon_r"] += f*(m["epsilon_r"]-1)
            cell["sigma_S_m"] += f*m["sigma_S_m"]
            for pole in m.get("lorentz", []):
                cell.setdefault("lorentz", []).append(dict(pole, delta_epsilon=f*pole["delta_epsilon"]))
        cells.append(cell)
        fractions.append(parts)
    bands = [materials[k]["valid_nm"] for k,n in counts.items() if n]
    valid = None
    if bands:
        lo, hi = max(b[0] for b in bands), min(b[1] for b in bands)
        if lo <= hi:
            valid = [lo, hi]
    result = dict(shape=shape, pitch_nm=pitch_nm, samples=samples, materials=materials,
                  regions=regions, fractions=fractions, cells=cells, valid_nm=valid,
                  volume_nm3={k:n/len(offsets)*pitch_nm**3 for k,n in counts.items()})
    return json.loads(json.dumps(result, allow_nan=False))


def spectrum(*, geometry, wavelengths_nm):
    """Evaluate continuous relative permittivity at supported wavelengths."""
    if not wavelengths_nm or any(not _real(w) or w <= 0 for w in wavelengths_nm):
        raise ValueError("require positive vacuum wavelengths")
    rows = []
    band = geometry["valid_nm"]
    for w in wavelengths_nm:
        row = dict(wavelength_nm=w, epsilon_r=[])
        rows.append(row)
        if band is None or not band[0] <= w <= band[1]:
            row.update(status="outside_common_band", epsilon_r=None)
            continue
        omega = 2*math.pi*C/(w*1e-9)
        row.update(status="computed")
        for cell in geometry["cells"]:
            value = cell["epsilon_r"] + 1j*cell["sigma_S_m"]/(EPS*omega)
            for pole in cell.get("lorentz", []):
                resonance = pole["omega_rad_s"]**2
                denom = resonance-omega**2-1j*omega*pole["gamma_s_inv"]
                if denom == 0:
                    row.update(status="singular", epsilon_r=None)
                    break
                value += pole["delta_epsilon"]*resonance/denom
            if row["epsilon_r"] is None:
                break
            row["epsilon_r"].append([value.real, value.imag])
    result = dict(phase="exp(-iwt)", lines=rows, valid_nm=band, materials=geometry["materials"],
                  shape=geometry["shape"], pitch_nm=geometry["pitch_nm"],
                  ijk=[c["ijk"] for c in geometry["cells"]])
    json.dumps(result, allow_nan=False)
    return result
