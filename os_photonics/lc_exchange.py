"""Transfer a sampled stack to OS Optics LC, then import full reflected Jones fields."""
import dataclasses
import json

from . import solve


def mirror(*, wavelength_nm, layers, substrate_n, incident_n=1):
    """Build a native Mirror at one wavelength. Return its independent normal-incidence check."""
    import os_optics_lc as lc

    if not isinstance(layers, list) or any(
            not isinstance(layer, dict) or set(layer) != {"n", "thickness_nm"} for layer in layers):
        raise ValueError("supply n and thickness_nm for each isotropic layer")
    request = dict(task="film", polarization="s", wavelength_nm=wavelength_nm, angle_deg=0,
                   layers=layers, substrate_n=substrate_n, incident_n=incident_n)
    result = solve(request)["result"]
    indices = result["indices"]
    native = lc.Mirror(
        layers=tuple(lc.Layer(index=n, extinction=k, thickness_um=layer["thickness_nm"]/1000)
                     for (n, k), layer in zip(indices[1:-1], layers)),
        substrate_index=indices[-1][0], substrate_extinction=indices[-1][1],
        wavelength_nm=wavelength_nm)
    r = native.reflection_coefficient(wavelength_nm, indices[0][0])
    return native, dict(request=request, film_r=result["r"], lc_r=[float(r.real), float(r.imag)],
                        absolute_difference=float(abs(r-complex(*result["r"]))))


def _pairs(a):
    import numpy as np
    return np.stack((a.real, a.imag), axis=-1).tolist()


def pack(table, *, source):
    """Freeze a native LookupTable for absolute-phase reflection at one angle."""
    import numpy as np
    from os_optics_lc import LookupTable

    if not isinstance(source, str) or not source.strip():
        raise ValueError("supply a source note")
    if not isinstance(table, LookupTable):
        raise ValueError("need a native LookupTable")
    sampling = dict(table.sampling)
    if (sampling["normalization"] != "ideal mirror (perfect conductor) at the reference plane = identity"
            or sampling["phase_convention"] != "exp(-i omega t); field multiplied by exp(+i phase)"):
        raise ValueError("unknown phase reference")
    sampling["cell"] = dataclasses.asdict(sampling["cell"])
    record = dict(schema="os-photonics/lc-reflection/1", source=source, sampling=sampling,
                  wavelength_nm=table.wavelength_nm, levels=table.levels.tolist(),
                  voltages_v=table.voltages_v.tolist(),
                  # A PEC at the face has tangential electric reflection -I.
                  reflection_xy=_pairs(-table.jones))
    if table.incident.polar_deg:
        record.update(schema="os-photonics/lc-reflection/2",
                      polar_deg=table.incident.polar_deg,azimuth_deg=table.incident.azimuth_deg)

    def convert(value):
        if isinstance(value, (np.generic, np.ndarray)):
            return value.tolist()
        raise TypeError(f"unexpected sampling metadata {type(value)}")

    return json.loads(json.dumps(record, allow_nan=False, default=convert))


def outgoing(record, *, pattern, incident_xy, dx_nm, dy_nm, z_nm=0):
    """Apply a saved local Jones array and make a waves request in the outward frame."""
    import numpy as np

    extra = {}
    if record.get("schema") == "os-photonics/lc-reflection/2":
        theta,phi = np.radians([record["polar_deg"],record["azimuth_deg"]])
        if not (0<theta<np.pi/2 and np.isfinite(phi)):
            raise ValueError("expected oblique incidence from +Z")
        extra["carrier_uv"] = [float(np.sin(theta)*v) for v in (np.cos(phi),np.sin(phi))]
    elif record.get("schema") != "os-photonics/lc-reflection/1":
        raise ValueError("unknown LC reflection format")
    if any(type(level) is bool for level in np.asarray(pattern, dtype=object).flat):
        raise ValueError("boolean drive levels are unsupported")
    pattern = np.asarray(pattern)
    levels = np.asarray(record["levels"])
    matrix = np.asarray(record["reflection_xy"])
    if (pattern.ndim != 2 or pattern.size == 0 or pattern.dtype.kind not in "iu"
            or levels.ndim != 1 or levels.dtype.kind not in "iu" or len(set(levels)) != levels.size
            or not np.isin(pattern, levels).all()):
        raise ValueError("supply a rectangular grid of available integer levels")
    if (matrix.shape != (levels.size, 2, 2, 2) or matrix.dtype.kind not in "fiu"
            or not np.isfinite(matrix).all()):
        raise ValueError("expected two by two complex matrices")
    field = np.asarray(incident_xy, dtype=complex)
    if field.shape not in ((2,), pattern.shape+(2,)) or not np.isfinite(field).all():
        raise ValueError("expected a uniform or per-pixel complex vector (Ex,Ey)")
    n = record["sampling"]["incident_index"]
    wave = record["wavelength_nm"]
    if not all(type(x) in (float, int) and np.isfinite(x) and x > 0 for x in (dx_nm, dy_nm, wave, n)):
        raise ValueError("positive pitch, wavelength and medium index required")
    if type(z_nm) not in (int, float) or not np.isfinite(z_nm) or z_nm < 0:
        raise ValueError("nonnegative outgoing distance required")
    order = np.argsort(levels)
    rows = order[np.searchsorted(levels[order], pattern)]
    reflected = np.einsum("...ij,...j->...i", (matrix[..., 0]+1j*matrix[..., 1])[rows], field)
    return dict(task="waves", n=n, wavelength_nm=wave, dx_nm=dx_nm, dy_nm=dy_nm, z_nm=z_nm,
                ex=_pairs(reflected[..., 0]), ey=_pairs(reflected[..., 1]), **extra)
