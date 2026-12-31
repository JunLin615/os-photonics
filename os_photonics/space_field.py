"""Reciprocal vector diffraction between posed, opaque, one-sided windows."""
import json
import sys

import numpy as np

from . import port_load
from .port_receiver import _frequency
from .space_bend import _axes
from .space_guide import _real, _complex, _pairs
from .space_link import _power


def _window(center_nm, axes, pitch_nm, modes):
    frame = _axes(axes)
    center = _real(center_nm, (3,))
    pitch = float(_real(pitch_nm, ()))
    if pitch <= 0 or np.ndim(modes) != 5:
        raise ValueError("need positive pitch and [mode,y,x,pol,re/im]")
    n, ny, nx = np.shape(modes)[:3]
    if not min(n, ny, nx):
        raise ValueError("empty window")
    u = _complex(modes, (n, ny, nx, 2)).reshape(n, -1).T
    if np.linalg.norm(u.conj().T@u-np.eye(n)) > 1e-10:
        raise ValueError("nonorthogonal power waves")
    xy = np.meshgrid(*[(np.arange(k)-(k-1)/2)*pitch for k in (nx, ny)])
    points = center+np.stack(xy, axis=-1).reshape(-1, 2)@frame[:, :2].T
    return dict(frame=frame, center=center, points=points, pitch=pitch, basis=u,
                half=pitch*np.array([nx, ny])/2, shape=(ny, nx, 2))


def _inside(points, w):
    xy = (points-w["center"])@w["frame"][:, :2]
    return ((xy >= -w["half"]) & (xy < w["half"])).all(axis=-1)


def _transport(d, frame, cosine):
    # Shortest rotation of both transverse axes from local +z onto d.
    correction = (d+frame[:, 2])/(1+cosine[..., None])
    return frame[:, :2]-correction[..., None]*(d@frame[:, :2])[..., None, :]


def _pair(windows, i, j, wave, tile):
    """Yield receiver/source pixel blocks. Reverse field map uses transpose."""
    a, b = windows[i], windows[j]
    for start in range(0, len(a["points"]), tile):
        x = a["points"][start:start+tile]
        for stop in range(0, len(b["points"]), tile):
            y = b["points"][stop:stop+tile]
            delta = y[:, None]-x
            distance = np.linalg.norm(delta, axis=-1)
            valid = distance > 0
            r = np.where(valid, distance, 1)
            d = delta/r[..., None]
            ci = np.maximum(d@a["frame"][:, 2], 0)
            cj = np.maximum(-d@b["frame"][:, 2], 0)
            valid &= (ci > 0) & (cj > 0)
            valid &= a["owned"][start:start+len(x)] & b["owned"][stop:stop+len(y), None]
            for k, w in enumerate(windows):
                if k in (i, j):
                    continue
                n = w["frame"][:, 2]
                den = delta@n
                t = np.divide((w["center"]-x)@n, den, where=den != 0, out=np.zeros_like(den))
                hit = (t > 1e-12) & (t < 1-1e-12)
                valid &= ~(hit & _inside(x+np.where(hit, t, 0)[..., None]*delta, w))
            if not valid.any():
                continue
            # Midpoint area weights for sqrt(W) pixel waves.
            g = (a["pitch"]*b["pitch"]*np.sqrt(ci*cj)*np.exp(2j*np.pi*r/wave)
                 / (1j*wave*r))
            p = _transport(d, a["frame"], ci)
            q = _transport(-d, b["frame"], cj)
            kernel = (q.swapaxes(-1,-2)@p)*np.where(valid, g, 0)[..., None, None]
            yield (slice(2*start, 2*(start+len(x))), slice(2*stop, 2*(stop+len(y))),
                   kernel.transpose(0, 2, 1, 3).reshape(2*len(y), 2*len(x)))


def _build(windows, wavelength_nm, tile=64):
    wave = float(_real(wavelength_nm, ()))
    if wave <= 0 or len(windows) < 2 or type(tile) is not int or tile < 1:
        raise ValueError("need positive wavelength, tile and at least two windows")
    panes = [_window(**w) for w in windows]
    size = sum(w["basis"].shape[1] for w in panes)
    offset = 0
    for i, w in enumerate(panes):
        u = w["basis"]
        w["cols"] = slice(offset, offset+u.shape[1])
        offset += u.shape[1]
        w["field"] = np.zeros((len(u), size), complex)
        w["owned"] = np.ones(len(w["points"]), bool)
        for earlier in panes[:i]:
            normal = earlier["frame"][:, 2]
            if (np.linalg.norm(np.cross(normal, w["frame"][:, 2])) < 1e-12
                    and abs((w["center"]-earlier["center"])@normal) < 1e-12*wave):
                w["owned"] &= ~_inside(w["points"], earlier)
        for j, v in enumerate(panes[:i]):
            for x, y, kernel in _pair(panes, j, i, wave, tile):
                w["field"][y, v["cols"]] += kernel@v["basis"][x]
                v["field"][x, w["cols"]] += kernel.T@u[y]
    matrix = np.vstack([w["basis"].T@w["field"] for w in panes])
    gram = sum(w["field"].conj().T@w["field"] for w in panes)
    gain = float(np.linalg.eigvalsh(gram)[-1])

    def audit(outgoing, samples=False):
        rows = []
        for w in panes:
            field = w["field"]@outgoing
            modes = w["basis"].T@field
            row = dict(intercepted_W=_power(field), received=_pairs(modes),
                       unresolved_mode_W=_power(field)-_power(modes),
                       shadowed_coplanar_pixels=int(sum(~w["owned"])))
            if samples:
                row["field_sqrt_W"] = _pairs(field.reshape(w["shape"]))
            rows.append(row)
        total = _power(outgoing)
        return dict(windows=rows, emitted_W=total, absorbed_W=None, max_intercept_fraction=gain,
                    uncaptured_W=total-sum(row["intercepted_W"] for row in rows))

    return matrix, gain, audit


def solve(*, windows, wavelength_nm, drive, returns=None, network=None, tile=64, samples=False):
    """Solve b=drive+R S b, where S maps emitted modes b to received modes."""
    s, gain, audit = _build(windows, wavelength_nm, tile)
    n = len(s)
    source = _complex(drive, (n,))
    base = dict(wavelength_nm=wavelength_nm, phase="exp(-iwt)", power_unit="W",
                S=_pairs(s), max_intercept_fraction=gain)
    if gain > 1+1e-10:
        return dict(base, status="unresolved_interception")
    if network is not None:
        if returns is not None:
            raise ValueError("choose one return operator")
        link = network["link"]
        tol = float(_real(network["tolerance_nm"], ()))
        reg = dict(channels=network["channels"], reference_planes_nm=[0]*n, tolerance_nm=tol)
        if abs(float(299792458000000000/_frequency(link["frequency_Hz"]))-wavelength_nm) > tol:
            raise ValueError("native wavelength mismatch")
        model = port_load.optics(networks=[link], **reg)
        if model["uncovered"]:
            return dict(base, status="unresolved_return", gaps=model["uncovered"])
        returns = model["samples"][0]["S"]
    r = np.zeros_like(s) if returns is None else _complex(returns, s.shape)
    if np.linalg.norm(r, 2) > 1+1e-10:
        raise ValueError("active return")
    loop = np.eye(n)-r@s
    if np.linalg.matrix_rank(loop) < n:
        return dict(base, status="unresolved_return")
    b = np.linalg.solve(loop, source)
    a = s@b
    if network is not None:
        base["native"] = port_load.trace(network=link, outgoing=_pairs(a), **reg)
    base.update(audit(b, samples))
    return dict(base, status="solved", emitted=_pairs(b), received=_pairs(a),
                condition=float(np.linalg.cond(loop)), residual_sqrt_W=float(np.linalg.norm(loop@b-source)),
                net_drive_W=_power(b)-_power(r@a), unreturned_W=_power(a)-_power(r@a))


def example():
    """One tilted receiver and one fully shadowed receiver."""
    def window(center, axes):
        return dict(center_nm=center, axes=axes, pitch_nm=500,
                    modes=_pairs(np.array([[[[1, 0]]]], complex)))

    return dict(wavelength_nm=1000, windows=[
        window([0,0,0], np.eye(3).tolist()),
        window([0,0,10000], [[.8,0,.6],[0,-1,0],[.6,0,-.8]]),
        window([0,0,20000], np.diag([1,-1,-1]).tolist())],
        drive=[[1,0],[0,0],[0,0]], returns=_pairs(.5*np.eye(3)), samples=True)


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
