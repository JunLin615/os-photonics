"""Finite parallel pupil links in a global coherent spatial guide circuit."""
import json
import sys

import numpy as np

from . import port_load, space_bend, space_guide as sg
from .port_receiver import _frequency


def _power(a):
    return float(np.vdot(a, a).real)


def _link(a, b, shape, pitch_nm, wavelength_nm, distance_nm, padding, *,
          window_a=None, window_b=None, offset_nm=(0, 0)):
    nx, ny = shape
    pitch, wave, distance = sg._real([pitch_nm, wavelength_nm, distance_nm], (3,))
    if min(pitch, wave) <= 0 or distance < 0 or type(padding) is not int or padding < 0:
        raise ValueError("check pitch, wavelength, distance and padding")
    fx, fy = np.meshgrid(*[np.fft.fftfreq(n+2*padding, pitch) for n in shape])
    kz = np.sqrt((wave**-2-fx**2-fy**2).astype(complex))
    dx, dy = sg._real(offset_nm, (2,))
    transfer = np.exp(2j*np.pi*distance*kz)
    shift = np.exp(2j*np.pi*(dx*fx+dy*fy))

    def mask(w):
        x = np.ones((ny, nx)) if w is None else sg._real(w, (ny, nx))
        if x.min() < 0 or x.max() > 1:
            raise ValueError("amplitude transmission must be in [0,1]")
        return np.repeat(x.ravel(), 2)[:, None]

    def direction(u, v, start, end, h):
        source = mask(start)*u
        field = np.zeros((*h.shape, 2, u.shape[1]), complex)
        crop = np.s_[padding:padding+ny, padding:padding+nx]
        field[crop] = source.reshape(ny, nx, 2, -1)
        spec = np.fft.fft2(field, axes=(0,1))
        plane = np.fft.ifft2(spec*h[...,None,None], axes=(0,1))
        pupil = plane[crop].reshape(source.shape)
        accepted = mask(end)*pupil
        # Incoming basis is the time reverse of outgoing.
        t = v.T@accepted
        levels = [x.conj().T@x for x in
                  (u, source, plane.reshape(-1, u.shape[1]), pupil, accepted, t)]

        def account(drive):
            powers = [float(np.vdot(drive, g@drive).real) for g in levels]
            return dict(input_W=powers[0], output_W=powers[5],
                        launch_stop_W=powers[0]-powers[1], spectral_deficit_W=powers[1]-powers[2],
                        outside_W=powers[2]-powers[3], receiver_stop_W=powers[3]-powers[4],
                        unresolved_mode_W=powers[4]-powers[5], received=sg._pairs(t@drive))
        return t, account

    forward, ab = direction(a, b, window_a, window_b, transfer*shift)
    # Discrete transpose, including the unpaired Nyquist bin on even grids.
    reverse = (transfer*shift)[np.ix_((-np.arange(len(fy))) % len(fy),
                                     (-np.arange(fx.shape[1])) % fx.shape[1])]
    backward, ba = direction(b, a, window_b, window_a, reverse)
    return forward, backward, ab, ba


def propagate(*, a, b, pitch_nm, wavelength_nm, distance_nm, padding, incident=None, **options):
    """Orthogonal outgoing sampled modes per pupil in [mode,y,x,pol,re/im]."""
    if np.ndim(a) != 5 or not len(a) or not len(b):
        raise ValueError("need two nonempty mode banks")
    ny, nx = np.shape(a)[1:3]

    def basis(data):
        x = sg._complex(data, (len(data), ny, nx, 2)).reshape(len(data), -1).T
        if np.linalg.norm(x.conj().T@x-np.eye(len(data))) > 1e-10:
            raise ValueError("use unit orthogonal power waves")
        return x

    t, r, ab, ba = _link(basis(a), basis(b), [nx,ny], pitch_nm, wavelength_nm,
                         distance_nm, padding, **options)
    result = dict(forward=sg._pairs(t), reverse=sg._pairs(r), wavelength_nm=wavelength_nm)
    if incident is not None:
        x = sg._complex(incident, (len(a)+len(b),))
        result.update(ab=ab(x[:len(a)]), ba=ba(x[len(a):]))
    return result


def path(*, points_nm, up, boxes, modes, corners, links, incident, roll_rad=None, networks=(), fields=()):
    """Close all guided and registered pupil links at once, including native loads."""
    frames = sg.frames(points_nm, up, roll_rad)
    n, k = len(modes), len(corners)
    if (not n or len(set(modes)) != n or not k or len(frames) != k+1 or len(boxes) != k+1):
        raise ValueError("need distinct modes, at least one bend and a box per edge")
    wave = boxes[0]["wavelength_nm"]
    joints, keys, banks, info = [], [], {}, []
    for i, corner in enumerate(corners):
        s, names, face, dl, dr, _, pitch, spots = space_bend._aperture(
            left=boxes[i], right=boxes[i+1], keep=n, left_axes=frames[i]["local_to_world"],
            right_axes=frames[i+1]["local_to_world"], **corner)
        for side, field in spots.items():
            ids = [len(keys)+2*n+j for j,key in enumerate(names) if key.startswith(side+"/spot/")]
            if ids:
                banks[i,side] = ids, field, corner["shape"], pitch
        info.append(dict(face_axes=face.tolist(), trace_basis_change=[dl,dr]))
        keys.extend(f"{i}/{key}" for key in
                    [f"{side}/guided/{j}" for side in ("left","right") for j in range(n)]+names)
        joints.append(s)

    total = len(keys)
    local = np.zeros((total,total), complex)
    load = np.zeros_like(local)
    rhs = np.zeros((total,2*n), complex)
    offsets = np.cumsum([0]+[len(j) for j in joints])
    ends = []
    for i, s in enumerate(joints):
        start = offsets[i]
        local[start:offsets[i+1],start:offsets[i+1]] = s
        ends.extend([slice(start,start+n), slice(start+n,start+2*n)])
    for i, frame in enumerate(frames):
        neff = sg._real([m["n_eff"] for m in boxes[i]["modes"][:n]], (n,))
        phase = np.diag(np.exp(2j*np.pi*neff*frame["length_nm"]/wave))
        if i == 0:
            rhs[ends[0],:n] = phase
        elif i == k:
            rhs[ends[-1],n:] = phase
        else:
            left, right = ends[2*i-1:2*i+1]
            load[left,right] = load[right,left] = phase

    occupied = {i for i,name in enumerate(keys) if "/guided/" in name}

    def reserve(indices):
        if len(set(indices)) != len(indices) or occupied.intersection(indices):
            raise ValueError("each auxiliary channel may be wired only once")
        occupied.update(indices)

    audits, native = [], []
    for link in links:
        params = dict(link)
        ia, a, shape, pitch = banks[tuple(params.pop("a"))]
        ib, b, size, step = banks[tuple(params.pop("b"))]
        if tuple(shape) != tuple(size) or pitch != step:
            raise ValueError("register equal pupil grids")
        reserve(ia+ib)
        t, r, ab, ba = _link(a,b,shape,pitch,wave,**params)
        load[np.ix_(ib,ia)] = t
        load[np.ix_(ia,ib)] = r
        audits.append((ia,ib,ab,ba))
    shared = []
    for group in fields:
        from .space_field import _build, register
        ids, windows = [], []
        for pane in group["windows"]:
            pose = dict(pane)
            indices, basis, (nx, ny), pitch = banks[tuple(pose.pop("bank"))]
            ids.extend(indices)
            windows.append(dict(pose, pitch_nm=pitch,
                                modes=sg._pairs(basis.T.reshape(-1, ny, nx, 2))))
        reserve(ids)
        geometry = dict(windows=windows, screens=group.get("screens", ()))
        if "project" in group:
            geometry = register(project=group["project"], wavelength_nm=wave, **geometry)
        t, gain, audit = _build(**geometry, wavelength_nm=wave, tile=group.get("tile", 64))
        if gain > 1+1e-10:
            return dict(status="unresolved_interception", max_intercept_fraction=gain)
        if t is None:
            return dict(status="unresolved_return")
        load[np.ix_(ids, ids)] = t
        shared.append((ids, audit))
    for network in networks:
        names, link = network["channels"], network["link"]
        ids = [keys.index(key) for key in names]
        reserve(ids)
        tol = float(sg._real(network["tolerance_nm"], ()))
        if abs(float(299792458000000000/_frequency(link["frequency_Hz"]))-wave) > tol:
            raise ValueError("native wavelength mismatch")
        reg = dict(channels=names, reference_planes_nm=[0]*len(ids), tolerance_nm=tol)
        model = port_load.optics(networks=[link], **reg)
        if model["uncovered"]:
            return dict(status="unresolved_return", gaps=model["uncovered"])
        load[np.ix_(ids,ids)] = sg._complex(model["samples"][0]["S"], (len(ids),len(ids)))
        native.append((ids,link,reg))
    loop = np.eye(total)-load@local
    try:
        response = np.linalg.solve(loop, rhs)
    except np.linalg.LinAlgError:
        return dict(status="unresolved_return")
    drive = sg._complex(incident, (2*n,))
    incoming = response@drive
    outgoing = local@incoming
    matrix = rhs.T@local@response
    free = [i for i in range(total) if i not in occupied]
    for row, lo, hi in zip(info, offsets, offsets[1:]):
        row.update(unmatched_W=_power(incoming[lo:hi])-_power(outgoing[lo:hi]))
    extra = {"fields": [audit(outgoing[ids]) for ids, audit in shared]} if shared else {}
    return dict(status="solved", wavelength_nm=wave, frames=frames, bends=info, **extra,
                modes=modes, S=sg._pairs(matrix), outgoing=sg._pairs(matrix@drive),
                channels=keys, local_in=sg._pairs(incoming), local_out=sg._pairs(outgoing),
                condition=float(np.linalg.cond(loop)), phase="exp(-iwt)", power_unit="W",
                residual_sqrt_W=float(np.linalg.norm(loop@incoming-rhs@drive)),
                unlinked_W={keys[i]:_power(outgoing[i]) for i in free},
                links=[dict(ab=ab(outgoing[ia]),ba=ba(outgoing[ib])) for ia,ib,ab,ba in audits],
                native=[port_load.trace(network=link,outgoing=sg._pairs(outgoing[ids]),**reg)
                        for ids,link,reg in native])


if __name__ == "__main__":
    case = json.load(sys.stdin)
    print(json.dumps((path if "boxes" in case else propagate)(**case), allow_nan=False))
