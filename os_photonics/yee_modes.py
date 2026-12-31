"""Finite-plane propagating mode receivers for pulse spectra and peak phasors."""
import json
import math

from .yee3d import C, MU, directions


def _complex(pairs):
    import numpy as np
    a = np.asarray(pairs)
    if a.dtype.kind not in "fiu" or a.shape[-1:] != (2,) or not np.isfinite(a).all():
        raise ValueError("expected finite real/imaginary pairs")
    return a[..., 0] + 1j*a[..., 1]


def _pair(z):
    return [float(z.real), float(z.imag)]


def receive(*, maps, index, modes, phasor=False):
    """Project spatial E templates onto directional power waves at each plane."""
    import numpy as np
    if type(phasor) is not bool or not isinstance(modes, dict) or not modes:
        raise ValueError("supply named modes and a boolean phasor flag")
    pitch = maps["request"]["pitch_nm"]
    lines = maps["wavelengths_nm"]
    if (not len(lines) or any(not math.isfinite(x) or x <= 0 for x in [pitch, *lines])):
        raise ValueError("expected positive pitch and wavelengths")
    groups = {}
    for name, mode in modes.items():
        i, side = mode["plane"], mode["direction"]
        if (not isinstance(name, str) or not name or type(i) is not int
                or not 0 <= i < len(maps["planes"]) or side not in ("forward", "backward")):
            raise ValueError("invalid mode name, plane number or direction")
        groups.setdefault(i, {}).setdefault(side, []).append(name)
    unit = "W" if phasor else "J/Hz"
    out = dict(unit=unit, index=index, pitch_nm=pitch, phase="exp(-iwt)",
               source=maps["request"].get("source"), gate=maps.get("indices"),
               lines=[dict(wavelength_nm=w, channels={}, planes=[]) for w in lines])
    factor = .25 if phasor else 1.
    for i, sides in groups.items():
        p = maps["planes"][i]
        j = "xyz".index(p["axis"])
        if p["basis"] != ["xyz"[(j+1)%3], "xyz"[(j+2)%3]]:
            raise ValueError("use cyclic transverse axes")
        keys = ("E_V_m", "H_A_m") if phasor else ("E_V_s_m", "H_A_s_m")
        if any(len(p[k]) != len(lines) for k in keys):
            raise ValueError("missing or extra lines")
        for l, row in enumerate(out["lines"]):
            wave = row["wavelength_nm"]
            plane = {k:p[k] for k in ("axis", "index", "basis")}
            item = dict(plane, plane=i)
            row["planes"].append(item)
            for k, key in zip(keys, ("E_V_s_m", "H_A_s_m")):
                field = _complex(p[k][l])
                if field.ndim != 3 or field.shape[0] != 2 or (
                        k == keys[1] and field.shape != shape):
                    raise ValueError("expected two equal rectangular tangential maps")
                shape = field.shape
                plane[key] = [p[k][l]]
            # directions uses a one-sided pulse factor of 2; peak phasors use 1/2.
            data = directions(dict(request=maps["request"], wavelengths_nm=[wave],
                                   planes=[plane]), index=index)["planes"][0]
            split = data["lines"][0]
            item["unresolved_signed"] = factor*split["unresolved_J_Hz"]
            u, v = np.meshgrid(data["u_cycles_m"], data["v_cycles_m"], indexing="ij")
            r = np.hypot(u, v)
            valid = np.asarray(split["propagating"])
            a, b = u/np.where(r, r, 1), v/np.where(r, r, 1)
            a[r == 0] = 1
            c = np.sqrt(1-(r[valid]/(index/(wave*1e-9)))**2)
            weight = pitch*1e-9*np.sqrt(2*factor*index/(MU*C)*np.stack((c, 1/c)))
            for side in ("forward", "backward"):
                power = factor*split[side]["total_J_Hz"]
                ledger = item[side] = dict(total=power, captured=0., remainder=power)
                if side not in sides:
                    continue
                y = (_complex(split[side]["E_V_s_m"])[:, valid]*weight).ravel()
                columns = []
                for name in sides[side]:
                    template = _complex(modes[name]["E"])
                    if template.shape == (len(lines), *shape):
                        template = template[l]
                    if template.shape != shape:
                        raise ValueError("mode does not match plane sampling")
                    eu, ev = np.fft.fft2(template, norm="ortho")
                    vector = (np.stack((a*ev-b*eu, a*eu+b*ev))[:, valid]*weight).ravel()
                    norm = np.linalg.norm(vector)
                    if not norm:
                        raise ValueError("mode has no propagating component")
                    columns.append(vector/norm)
                basis = np.column_stack(columns)
                coeff, _, rank, singular = np.linalg.lstsq(basis, y, rcond=None)
                fitted = basis@coeff
                ledger.update(captured=float(np.vdot(fitted, fitted).real),
                              remainder=float(np.linalg.norm(y-fitted)**2),
                              rank=int(rank), singular_values=singular.tolist())
                for name, z, x in zip(sides[side], basis.conj().T@y, coeff):
                    row["channels"][name] = dict(amplitude=_pair(z), power=float(abs(z)**2),
                        coefficient=_pair(x) if rank == len(columns) else None,
                        direction=side, plane=i)
    json.dumps(out, allow_nan=False)
    return out


def transfer(*, signal, reference, incident, floor=0.):
    """Divide by the matched incident amplitude at each common vacuum wavelength."""
    if signal["unit"] != reference["unit"] or signal["phase"] != reference["phase"]:
        raise ValueError("normalize pulse and phasor studies separately")
    if not math.isfinite(floor) or floor < 0:
        raise ValueError("floor must be finite and nonnegative")
    refs = {r["wavelength_nm"]:r["channels"][incident] for r in reference["lines"]}
    if len(refs) != len(reference["lines"]):
        raise ValueError("duplicate reference wavelengths")
    rows = []
    for row in signal["lines"]:
        w = row["wavelength_nm"]
        ref = refs.get(w)
        reason = "missing" if ref is None else "weak" if ref["power"] <= floor else None
        ratios = {}
        if reason is None:
            for name, channel in row["channels"].items():
                z = complex(*channel["amplitude"])/complex(*ref["amplitude"])
                ratios[name] = dict(amplitude=_pair(z), power_ratio=abs(z)**2)
        rows.append(dict(wavelength_nm=w, unresolved=reason, channels=ratios))
    result = dict(incident=incident, floor=floor, unit=signal["unit"], lines=rows,
                  signal_source=signal["source"], reference_source=reference["source"])
    json.dumps(result, allow_nan=False)
    return result
