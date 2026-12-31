"""Finite rectangular gates over coherent propagating Jones orders."""
import json
import math
import sys

import numpy as np

from .rcwa import _real

C_NM_FS = 299.792458
Z0 = 376.730313668


def _axis(pairs):
    if not isinstance(pairs, list) or len(pairs) != 2:
        raise ValueError("expected two complex p,s pairs")
    v = np.array([complex(_real(x, False), _real(y, False)) for x, y in pairs])
    if not math.isclose(float(np.vdot(v, v).real), 1, rel_tol=1e-12):
        raise ValueError("expected unit p,s vector")
    return v


def _geometry(result):
    return (result["period_nm"], [(l["thickness_nm"], l.get("shift_nm", 0),
                                    [w for w, _ in l["segments"]]) for l in result["layers"]])


def _orders(response, side, level):
    if side == "I":
        theta, phi = map(math.radians, (response["angle_deg"], response["azimuth_deg"]))
        s = np.array([-math.sin(phi), math.cos(phi), 0])
        u = np.array([math.sin(theta)*math.cos(phi), math.sin(theta)*math.sin(phi),
                      math.cos(theta)])
        yield 0, u, np.stack((np.cross(s, u), s)), np.eye(2)
    else:
        for o in response[level]["orders"]:
            if o["side"] == side:
                matrix = np.array(o["jones"])
                yield (o["m"], np.array(o["direction"]), np.array([o["p"], o["s"]]),
                       matrix[..., 0] + 1j*matrix[..., 1])


def _window(responses, beams, level, *, side, center_nm, size_nm, distance_nm,
            start_fs, duration_fs, analyzer=None, orders=None):
    if side not in ("I", "R", "T"):
        raise ValueError("expected side I, R or T")
    if orders is not None and (not isinstance(orders, list) or not orders or
                               any(type(m) is not int for m in orders) or len(set(orders)) != len(orders)):
        raise ValueError("expected distinct order numbers")
    if _real(distance_nm, False) < 0:
        raise ValueError("distance_nm must be nonnegative")
    x, y = (_real(a, False) for a in center_nm)
    width, height = (_real(a) for a in size_nm)
    dt = _real(duration_fs)
    t = _real(start_fs, False) + dt/2
    axis = _axis(analyzer) if analyzer is not None else None
    sign = -1 if side == "R" else 1
    z = distance_nm if side == "T" else -distance_nm
    scale = width*height*dt*1e-33
    waves, E, H, vectors, groups = [], [], [], [], []
    for index, beam in enumerate(beams):
        response = responses[beam["response"]]
        n = response["substrate_n" if side == "T" else "incident_n"]
        v = _axis(beam["jones"])
        power = _real(beam["normal_W_m2"])
        phase = _real(beam["phase_rad"], False)
        group = beam.get("group", "shared")
        if not isinstance(group, str) or not group:
            raise ValueError("group must be a nonempty string")
        k0 = 2*np.pi/response["wavelength_nm"]
        for m, u, axes, matrix in _orders(response, side, level):
            if orders is not None and m not in orders:
                continue
            amplitude = matrix @ v
            if axis is not None:
                amplitude = axis*np.vdot(axis, amplitude)
            # Normalize per unit area of the plane, not area normal to the ray.
            field = (amplitude @ axes)*np.exp(1j*phase)*math.sqrt(2*Z0*power/(n*abs(u[2])))
            E.append(field)
            H.append((n/Z0)*np.cross(u, field))
            vectors.append(np.r_[k0*n*u, -k0*C_NM_FS])
            groups.append(group)
            waves.append(dict(beam=index, m=m, self_J=float(scale*power*np.vdot(amplitude, amplitude).real)))
    if not waves:
        return dict(waves=[], self_J=0., interference_J=0., energy_J=0.)
    vectors = np.array(vectors)
    groups = np.array(groups)
    E, H = np.array(E), np.array(H)
    # Ordered products include both i,j and j,i. A single row is kept at a time.
    rows = []
    for i, vector in enumerate(vectors):
        delta = vectors-vector
        kernel = np.exp(1j*(delta @ [x, y, z, t]))*(groups == groups[i])
        for j, length in ((0, width), (1, height), (3, dt)):
            kernel *= np.sinc(delta[:, j]*(length/(2*np.pi)))
        flux = E[:, 0]*H[i, 1].conjugate() - E[:, 1]*H[i, 0].conjugate()
        kernel[i] = 0
        rows.append(float((kernel @ flux).real))
    independent = math.fsum(o["self_J"] for o in waves)
    interference = scale*sign*.5*math.fsum(rows)
    return dict(waves=waves, self_J=independent, interference_J=interference,
                energy_J=independent+interference)


def expose(*, responses, beams, windows):
    """Reuse trusted conical responses without repeating the modal solve."""
    if not responses or not beams or not windows:
        raise ValueError("responses, beams and windows required")
    materials = {}
    for r in responses:
        if r["schema"] != "os-photonics/rcwa-conical/1" or _geometry(r) != _geometry(responses[0]):
            raise ValueError("expected conical responses for one geometry")
        data = (r["layers"], r["incident_n"], r["substrate_n"])
        if materials.setdefault(r["wavelength_nm"], data) != data:
            raise ValueError("materials disagree at shared wavelength")
    for beam in beams:
        if set(beam) - {"response", "normal_W_m2", "phase_rad", "jones", "group"}:
            raise ValueError("unknown beam field")
        index = beam["response"]
        if type(index) is not int or not 0 <= index < len(responses):
            raise ValueError("unknown response")
    results = []
    for window in windows:
        low, high = (_window(responses, beams, level, **window) for level in ("coarse", "fine"))
        results.append(dict(window=window, coarse=low, fine=high,
                            change_J=high["energy_J"]-low["energy_J"]))
    report = dict(schema="os-photonics/rcwa-receiver/1", beams=beams, results=results,
                  response_status=[r["status"] for r in responses],
                  sources=[r["source"] for r in responses], propagating_only=True)
    json.dumps(report, allow_nan=False)
    return report


if __name__ == "__main__":
    json.dump(expose(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
