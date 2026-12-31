"""Discrete parallel transport and bidirectional power waves along a spatial polyline."""
from fractions import Fraction
import json
import math
import sys

import numpy as np


def _real(x, shape):
    a = np.asarray(x)
    if a.shape != shape or a.dtype.kind not in "iuf" or not np.isfinite(a).all():
        raise ValueError(f"expected finite real data of shape {shape}")
    return a.astype(float)


def _complex(x, shape):
    a = _real(x, shape+(2,))
    return a[..., 0]+1j*a[..., 1]


def _pairs(a):
    return np.stack((a.real, a.imag), axis=-1).tolist()


def _unit(x):
    d = np.linalg.norm(x)
    if not np.isfinite(d) or d == 0:
        raise ValueError("zero or unresolved axis")
    return x/d


def frames(points_nm, up, roll_rad=None):
    """One right-handed frame per edge, up projected to initial local y."""
    count = len(points_nm)-1
    if count < 1:
        raise ValueError("need two or more points")
    points = _real(points_nm, (count+1, 3))
    roll = np.zeros(count) if roll_rad is None else _real(roll_rad, (count,))
    result = []
    for i, edge in enumerate(np.diff(points, axis=0)):
        t = _unit(edge)
        if i == 0:
            x = np.cross(_unit(_real(up, (3,))), t)
            if np.linalg.norm(x) < 1e-12:
                raise ValueError("up parallel to first edge")
        else:
            # Shortest rotation between tangents, applied to the unrolled x.
            axis = np.cross(previous, t)
            denom = 1+previous@t
            if denom < 1e-12:
                raise ValueError("ambiguous reversal, sample the bend more finely")
            x = x+np.cross(axis, x)+np.cross(axis, np.cross(axis, x))/denom
        y = _unit(np.cross(t, x))
        x = np.cross(y, t)
        previous = t
        c, s = math.cos(roll[i]), math.sin(roll[i])
        axes = np.column_stack((c*x+s*y, -s*x+c*y, t))
        result.append(dict(origin_nm=points[i].tolist(), length_nm=float(np.linalg.norm(edge)),
                           local_to_world=axes.tolist(), roll_rad=float(roll[i])))
    return result


def heat(frames, cells):
    """Rotate local oriented boxes into bench coordinates, retaining integrated watts."""
    boxes = []
    for cell in cells:
        i = cell["segment"]
        if type(i) is not int or not 0 <= i < len(frames):
            raise ValueError("invalid segment")
        frame = frames[i]
        r = _real(frame["local_to_world"], (3, 3))
        if np.linalg.norm(r.T@r-np.eye(3)) > 1e-10 or np.linalg.det(r) < 0:
            raise ValueError("expected proper rotation")
        center = _real(cell["center_nm"], (3,))
        size = _real(cell["size_nm"], (3,))
        w = float(_real(cell["power_W"], ()))
        length = float(_real(frame["length_nm"], ()))
        if (size <= 0).any() or w < 0 or not size[2]/2 <= center[2] <= length-size[2]/2:
            raise ValueError("positive local cell must lie along segment, nonnegative W")
        boxes.append(dict(segment=i, center_m=((_real(frame["origin_nm"], (3,))+r@center)*1e-9).tolist(),
                          axes=r.tolist(), size_m=(size*1e-9).tolist(), power_W=w))
    return dict(boxes=boxes, total_W=math.fsum(b["power_W"] for b in boxes))


def _through(t):
    z = np.zeros_like(t)
    return np.block([[z, t.T], [t, z]])


def _block(row, n):
    if set(row) not in ({"S"}, {"S", "unit_W"}):
        raise ValueError("expected S with optional unit_W")
    matrix = _complex(row["S"], (2*n, 2*n))
    watts = _real(row.get("unit_W", np.ones(2*n)), (2*n,))
    if (watts <= 0).any():
        raise ValueError("orthogonal propagating modes require positive unit_W")
    scale = np.sqrt(watts)
    matrix = matrix*scale[:, None]/scale
    if not np.isfinite(matrix).all() or np.linalg.norm(matrix, 2) > 1+1e-10:
        raise ValueError("active or unresolved power-wave block")
    return matrix


def _join(a, b, n):
    # Eliminate waves at the internal connection for every external unit drive.
    al, ar = np.split(a, 2)
    bl, br = np.split(b, 2)
    loop = np.eye(n)-ar[:, n:]@bl[:, :n]
    forward = np.linalg.solve(loop, np.hstack((ar[:, :n], ar[:, n:]@bl[:, n:])))
    zero = np.zeros((n, n))
    backward = bl[:, :n]@forward+np.hstack((zero, bl[:, n:]))
    combined = np.vstack((np.hstack((al[:, :n], zero))+al[:, n:]@backward,
                          br[:, :n]@forward+np.hstack((zero, br[:, n:]))))
    return combined, (forward, backward), float(np.linalg.cond(loop))


def solve(*, points_nm, up, wavelength_nm, modes, segments, roll_rad=None, joints=None,
          incident=None):
    """Frequency-local segment and corner scattering in endpoint frame order."""
    path = frames(points_nm, up, roll_rad)
    n = len(modes)
    wave = float(_real(wavelength_nm, ()))
    if (wave <= 0 or len(segments) != len(path) or not isinstance(modes, list) or not n
            or not all(isinstance(m, str) and m.strip() for m in modes) or len(set(modes)) != n):
        raise ValueError("need positive wavelength, one block per edge and distinct modes")
    if joints is not None and len(joints) != len(path)-1:
        raise ValueError("one joint per interior vertex")
    drive = None if incident is None else _complex(incident, (2*n,))
    blocks = []
    for i, (frame, row) in enumerate(zip(path, segments)):
        if i:
            if joints is not None:
                blocks.append(_block(joints[i-1], n))
            elif modes == ["x", "y"]:
                delta = frame["roll_rad"]-path[i-1]["roll_rad"]
                c, s = math.cos(delta), math.sin(delta)
                blocks.append(_through(np.array([[c, s], [-s, c]])))
            else:
                raise ValueError("supply explicit joints outside the transported x,y pair")
        if set(row) == {"n_eff"}:
            neff = _complex(row["n_eff"], (n,))
            if (neff.imag < 0).any():
                raise ValueError("negative attenuation")
            blocks.append(_through(np.diag(np.exp(2j*np.pi*neff*frame["length_nm"]/wave))))
        else:
            blocks.append(_block(row, n))
    links, conditions = [], []
    matrix = blocks[0]
    for i, block in enumerate(blocks[1:], 1):
        try:
            matrix, link, cond = _join(matrix, block, n)
        except np.linalg.LinAlgError:
            return dict(status="unresolved_connection", block=i, frames=path)
        links.append(link)
        conditions.append(cond)
    gain = float(np.linalg.norm(matrix, 2))
    sample = dict(frequency_Hz=str(Fraction(299792458000000000)/Fraction(str(wavelength_nm))),
                  wavelength_nm=wave, power_unit="W", channels=[s+m for s in ("left/", "right/") for m in modes],
                  reference_planes_nm=[0.]*n+[math.fsum(f["length_nm"] for f in path)]*n,
                  S=_pairs(matrix), status="solved", passive=gain <= 1+1e-10, max_amplitude_gain=gain)
    result = dict(status="solved", frames=path, samples=[sample], uncovered=[], phase="exp(-iwt)",
                  power_unit="W", basis="orthogonal_power_waves", connection_condition=conditions)
    if drive is not None:
        entries = []
        result["outgoing"] = _pairs(matrix@drive)
        for i in reversed(range(len(blocks))):
            if i:
                f, b = links[i-1]
                local = np.r_[f@drive, drive[n:]]
                drive = np.r_[drive[:n], b@drive]
            else:
                local = drive
            out = blocks[i]@local
            entries.append(dict(kind="joint" if i%2 else "segment", index=i//2,
                                incident=_pairs(local), outgoing=_pairs(out),
                                deficit_W=float(np.vdot(local, local).real-np.vdot(out, out).real)))
        result["blocks"] = entries[::-1]
    return result


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
