"""Reciprocal matched aperture model for spatial waveguide junctions."""
import json
import sys

import numpy as np

from . import space_guide as sg

Z0 = 376.730313668


def _axes(a):
    a = sg._real(a, (3, 3))
    if np.linalg.norm(a.T@a-np.eye(3)) > 1e-10 or np.linalg.det(a) < 0:
        raise ValueError("need right-handed frames")
    return a


def _trace(box, axes, face, points):
    """Map piecewise constant PEC cell fields onto a shared miter plane."""
    ny, nx = box["ny"], box["nx"]
    local = points@axes
    ij = np.floor(local[:, :2]/box["spacing_nm"] + [nx/2, ny/2]).astype(int)
    inside = ((ij >= 0) & (ij < [nx, ny])).all(axis=1)
    i, j = ij[inside].T
    for mode in box["modes"]:
        f = mode["fields"]

        def cell(key, dy, dx):
            a = sg._complex(f[key], (ny+dy, nx+dx))
            return np.mean([a[j+y, i+x] for y in range(dy+1) for x in range(dx+1)], axis=0)

        e = np.column_stack((cell("Ex_V_m",1,0), cell("Ey_V_m",0,1), cell("Ez_V_m",1,1)))
        h = np.column_stack((cell("Hx_A_m",0,1), cell("Hy_A_m",1,0), cell("Hz_A_m",0,0)))
        rotate = axes.T@face
        e, h = e@rotate, h@rotate
        beta = float(sg._real(mode["beta_rad_m"], ()))
        if beta <= 0:
            raise ValueError("need propagating modes")
        phase = np.exp(1j*beta*1e-9*local[inside, 2])
        trace = np.zeros((len(points), 2), complex)
        trace[inside] = (e[:, :2]+Z0*h[:, [1,0]]*[1,-1])*phase[:, None]
        yield trace.ravel()


def _basis(box, axes, face, points, uv, spots, wave, shape):
    columns = list(_trace(box, axes, face, points))
    for spot in spots:
        if set(spot) == {"field"}:
            columns.append(sg._complex(spot["field"], (*shape[::-1], 2)).ravel())
            continue
        waist = sg._real(spot["waist_nm"], (2,))
        pol = sg._complex(spot["polarization"], (2,))
        tilt = sg._real(spot.get("direction_cosines", [0,0]), (2,))
        if min(waist) <= 0 or np.linalg.norm(tilt) >= 1:
            raise ValueError("need positive waists and forward direction")
        xy = uv-sg._real(spot["center_nm"], (2,))
        amplitude = np.exp(-((xy/waist)**2).sum(axis=1)+2j*np.pi*(xy@tilt)/wave)
        columns.append((amplitude[:, None]*pol).ravel())
    a = np.column_stack(columns)
    norms = np.linalg.norm(a, axis=0)
    if not np.isfinite(norms).all() or min(norms) <= 0:
        raise ValueError("empty or unresolved trace")
    a /= norms
    if np.linalg.matrix_rank(a) != len(columns):
        raise ValueError("linearly dependent aperture channels")
    q, r = np.linalg.qr(a, mode="reduced")
    q *= np.diag(r)/abs(np.diag(r))
    return q, float(np.linalg.norm(a-q, 2))


def _aperture(*, left, right, left_axes, right_axes, keep, pitch_nm, shape,
          left_spots=(), right_spots=()):
    """Build reciprocal miter S and the outgoing auxiliary beam bases."""
    wave = float(sg._real(left["wavelength_nm"], ()))
    pitch = float(sg._real(pitch_nm, ()))
    nl, nr = len(left["modes"]), len(right["modes"])
    if (wave <= 0 or wave != right["wavelength_nm"] or pitch <= 0 or len(shape) != 2
            or any(type(x) is not int or x <= 0 for x in shape)
            or type(keep) is not int or not 1 <= keep <= min(nl, nr)
            or min(left["spacing_nm"], right["spacing_nm"]) <= 0):
        raise ValueError("check wavelength, sample counts, spacing and retained mode count")
    a, b = _axes(left_axes), _axes(right_axes)
    normal = sg._unit(a[:,2]+b[:,2])
    # Shortest rotation of left axes to the bisector.
    x = a[:,0]-(normal@a[:,0])*(a[:,2]+normal)/(1+a[:,2]@normal)
    face = np.column_stack((x, np.cross(normal,x), normal))
    grid = np.meshgrid(*[(np.arange(n)-(n-1)/2)*pitch for n in shape])
    uv = np.column_stack([c.ravel() for c in grid])
    points = uv@face[:,:2].T
    l, dl = _basis(left, a, face, points, uv, left_spots, wave, shape)
    r, dr = _basis(right, b, face, points, uv, right_spots, wave, shape)
    transfer = r.conj().T@l
    nr_all, nl_all = transfer.shape
    full = np.block([[np.zeros((nl_all,nl_all)), transfer.T],
                     [transfer, np.zeros((nr_all,nr_all))]])
    names = [side+"/"+kind+str(i) for side,n,s in
             (("left",nl,left_spots), ("right",nr,right_spots))
             for kind,indices in (("omitted/",range(keep,n)), ("spot/",range(len(s))))
             for i in indices]
    retained = [*range(keep), *range(l.shape[1],l.shape[1]+keep)]
    aux = [i for i in range(len(full)) if i not in retained]
    s = full[np.ix_(retained+aux, retained+aux)]
    return s, names, face, dl, dr, wave, pitch, {"left": l[:, nl:].conj(), "right": r[:, nr:]}


def solve(*, left, right, left_axes, right_axes, keep, pitch_nm, shape,
          left_spots=(), right_spots=(), returns=None, incident=None, network=None):
    """Reduce a miter to a reciprocal S block and resolve matched or loaded side ports."""
    s, names, face, dl, dr, wave, pitch, _ = _aperture(
        left=left, right=right, left_axes=left_axes, right_axes=right_axes, keep=keep,
        pitch_nm=pitch_nm, shape=shape, left_spots=left_spots, right_spots=right_spots)
    m, k = len(names), 2*keep
    evidence = {}
    if network is None:
        gains = np.zeros(m,complex) if returns is None else sg._complex(returns,(m,))
        if np.any(abs(gains) > 1):
            raise ValueError("active return")
        load = np.diag(gains)
    else:
        from . import port_load
        from .port_receiver import _frequency
        if returns is not None or not m or network["channels"] != names:
            raise ValueError("register native load in auxiliary order instead of scalar returns")
        tolerance = float(sg._real(network["tolerance_nm"], ()))
        link = network["link"]
        delta = float(299792458000000000/_frequency(link["frequency_Hz"])) - wave
        if tolerance < 0 or abs(delta) > tolerance:
            raise ValueError("register the load frequency at the modal wavelength")
        registration = dict(channels=names, reference_planes_nm=[0]*m, tolerance_nm=tolerance)
        model = port_load.optics(networks=[link], **registration)
        if model["uncovered"]:
            return dict(status="unresolved_return", auxiliary=names, gaps=model["uncovered"])
        row = model["samples"][0]
        load = sg._complex(row["S"], (m,m))
        evidence = dict(load=row, frequency_delta_nm=delta)
    loop = np.eye(m)-s[k:,k:]@load
    try:
        receive = np.linalg.solve(loop, s[k:,:k])
    except np.linalg.LinAlgError:
        return dict(status="unresolved_return", auxiliary=names)
    send = load@receive
    block = s[:k,:k]+s[:k,k:]@send
    result = dict(status="solved", **evidence, joint=dict(S=sg._pairs(block)), auxiliary=names,
                  face_axes=face.tolist(), trace_basis_change=[dl, dr],
                  return_condition=float(np.linalg.cond(loop)) if m else 1.,
                  receive=sg._pairs(receive), send=sg._pairs(send),
                  wavelength_nm=wave, pitch_nm=pitch, shape=shape)
    if incident is not None:
        drive = sg._complex(incident,(k,))
        out = block@drive
        received, sent = receive@drive, send@drive
        if network is not None:
            result["native"] = port_load.trace(network=link, outgoing=sg._pairs(received),
                                                **registration)
        net = abs(received)**2-abs(sent)**2
        result.update(outgoing=sg._pairs(out), received=sg._pairs(received),
                      returned=sg._pairs(sent), net_W=net.tolist(),
                      omitted_W=float(sum(w for w,name in zip(net,names) if "/omitted/" in name)),
                      spot_W=float(sum(w for w,name in zip(net,names) if "/spot/" in name)),
                      unmatched_W=float(sum(abs(drive)**2)-sum(abs(out)**2)-sum(net)))
    return result


def path(*, points_nm, up, boxes, modes, corners, roll_rad=None, incident=None):
    """Propagate retained PEC modes, then replay the local drives after all returns."""
    frames = sg.frames(points_nm, up, roll_rad)
    if len(boxes) != len(frames) or len(corners) != len(frames)-1:
        raise ValueError("need a box per edge and sampling per corner")
    n = len(modes)
    args = [dict(options, left=boxes[i], right=boxes[i+1], keep=n,
                 left_axes=frames[i]["local_to_world"], right_axes=frames[i+1]["local_to_world"])
            for i,options in enumerate(corners)]
    bends = [solve(**case) for case in args]
    if any(b["status"] != "solved" for b in bends):
        return dict(status="unresolved_return", bends=bends)
    segments = [dict(n_eff=[[m["n_eff"],0] for m in box["modes"][:n]]) for box in boxes]
    report = sg.solve(points_nm=points_nm, up=up, roll_rad=roll_rad, modes=modes,
                      wavelength_nm=boxes[0]["wavelength_nm"], segments=segments,
                      joints=[b["joint"] for b in bends], incident=incident)
    if "blocks" in report:
        bends = [solve(**case, incident=row["incident"])
                 for case,row in zip(args,report["blocks"][1::2])]
    return dict(report, bends=bends)


if __name__ == "__main__":
    data = json.load(sys.stdin)
    print(json.dumps((path if "boxes" in data else solve)(**data), allow_nan=False))
