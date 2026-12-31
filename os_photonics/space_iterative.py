"""Driven radiation exchange. Storage scales with pixels times Krylov restart."""
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres

from . import port_load
from .space_field import _scene, _pair, _return, _oblique
from .space_guide import _complex, _real, _pairs
from .space_link import _power


def run(windows, wavelength_nm, tile, screens, drive, returns, network,
        samples, illumination, *, rtol=1e-10, restart=20, cycles=10):
    """Close all passive returns on actual emitted pixel fields, in sqrt(W)."""
    wave, panes, operators, n = _scene(windows, wavelength_nm, tile, screens, False)
    rtol = float(_real(rtol, ()))
    if not 0 < rtol < 1 or any(type(v) is not int or v < 1 for v in (restart, cycles)):
        raise ValueError("need 0 < rtol < 1 and positive restart, cycles")
    k = len(windows)
    external, internal = panes[:k], panes[k:]
    size = 0
    for w in panes:
        w["pixels"] = slice(size, size+2*len(w["points"]))
        size = w["pixels"].stop
    base = dict(phase="exp(-iwt)", wavelength_nm=wave, power_unit="W",
                S=None, max_intercept_fraction=None, absorbed_W=None,
                pixel_components=size, restart=restart, rtol=rtol)
    if not n and (network is not None or returns is not None or len(drive)):
        raise ValueError("need modes for modal drive and returns")
    r, reg = _return(n, wave, returns, network)
    if network is not None and r is None:
        return dict(base, status="unresolved_return", gaps=reg)

    def inject(modes, result):
        offset = 0
        for w in external:
            u = w["basis"]
            result[w["pixels"]] = u@modes[offset:offset+u.shape[1]]
            offset += u.shape[1]

    source = np.zeros(size, complex)
    if n:
        inject(_complex(drive, (n,)), source)
    if illumination is not None:
        if len(illumination) != k:
            raise ValueError("one illumination per window")
        for w, values in zip(external, illumination):
            if values is not None:
                source[w["pixels"]] += _complex(values, w["shape"]).ravel()

    # Bound the 2-norm by the maximum row sum of a symmetric
    # nonnegative matrix of pane-pair Frobenius norms. Keep only row sums.
    bounds = np.zeros(len(panes))
    bounded = False

    for a, b in zip(internal[::2], internal[1::2]):
        if "angular" in a:
            a["opposite"], b["opposite"] = b["pixels"], a["pixels"]

    def propagate(outgoing):
        nonlocal bounded
        incoming = np.zeros_like(outgoing)
        scattered = np.zeros_like(outgoing)

        def transfer(receiver, target, kernel, field, d, valid):
            face = receiver["pixels"]
            if "angular" not in receiver:
                incoming[face][target] += kernel@field
                return
            # Preserve each incident angular contribution through scattering.
            ny, nx = valid.shape
            rays = (kernel.reshape(ny, 2, nx, 2)*field.reshape(nx, 2)).sum(axis=-1)
            incoming[face][target] += rays.sum(axis=-1).ravel()
            local = d[valid]@receiver["frame"]
            op = _oblique(receiver["angular"], receiver["location"], wave, local, axial=True)
            if np.linalg.norm(op, 2, axis=(-2,-1)).max() > 1+1e-10:
                raise ValueError("active angular screen")
            # Symmetric air splitter. First column block is [reflection, transmission].
            both = np.zeros((ny, nx, 4), complex)
            both[valid] = (op[:, :, :2]@rays.swapaxes(1,2)[valid][..., None])[..., 0]
            summed = both.sum(axis=1)
            scattered[face][target] += summed[:, :2].ravel()
            scattered[receiver["opposite"]][target] += summed[:, 2:].ravel()

        for i, a in enumerate(panes):
            left = a["pixels"]
            for j in range(i):
                b = panes[j]
                if a["points"] is b["points"]:
                    continue
                right = b["pixels"]
                if bounded and not outgoing[left].any() and not outgoing[right].any():
                    continue
                squared = 0.
                for x, y, block, d, valid in _pair(panes, j, i, wave, tile, directions=True):
                    transfer(a, y, block, outgoing[right][x], d, valid)
                    transfer(b, x, block.T, outgoing[left][y], -d.swapaxes(0,1), valid.T)
                    if not bounded:
                        squared += _power(block)
                if not bounded:
                    bounds[i] += np.sqrt(squared)
                    bounds[j] += np.sqrt(squared)
        bounded = True
        return incoming, scattered

    def project(incoming):
        return [w["basis"].T@incoming[w["pixels"]] for w in external]

    def scatter(incoming, outgoing):
        if r is not None:
            inject(r@np.concatenate(project(incoming)), outgoing)
        for i, op in enumerate(operators):
            if op is None:
                continue
            a, b = (w["pixels"] for w in internal[2*i:2*i+2])
            data = np.hstack([incoming[z].reshape(-1, 2) for z in (a,b)])
            both = (op@data[..., None])[..., 0]
            outgoing[a] = both[:, :2].ravel()
            outgoing[b] = both[:, 2:].ravel()
        return outgoing

    history = []
    info = 0
    if operators or r is not None:
        loop = LinearOperator((size,size), dtype=complex,
                              matvec=lambda x: x-scatter(*propagate(x)))
        emitted, info = gmres(loop, source, rtol=rtol, atol=0, restart=restart,
                              maxiter=cycles, callback=history.append, callback_type="pr_norm")
    else:
        emitted = source
    incoming, scattered = propagate(emitted)
    returned = scatter(incoming, scattered)
    residual = float(np.linalg.norm(emitted-source-returned))
    base.update(iterations=len(history), residual_sqrt_W=residual,
                intercept_upper_bound=float(max(bounds)**2))
    if info or not residual <= rtol*np.linalg.norm(source):
        return dict(base, status="unresolved_return")

    rows = []
    received = project(incoming)
    for w, modes in zip(external, received):
        face = w["pixels"]
        incident = _power(incoming[face])
        row = dict(intercepted_W=incident, received=_pairs(modes),
                   emitted_W=_power(emitted[face]), unresolved_mode_W=incident-_power(modes),
                   shadowed_coplanar_pixels=int(sum(~w["owned"])))
        if samples:
            row.update(field_sqrt_W=_pairs(incoming[face].reshape(w["shape"])),
                       outgoing_sqrt_W=_pairs(emitted[face].reshape(w["shape"])))
        rows.append(row)

    surfaces = []
    apparent_gain = False
    for a, b in zip(internal[::2], internal[1::2]):
        def faces(x):
            return np.stack([x[w["pixels"]].reshape(w["shape"]) for w in (a,b)])

        # Evaluate the exact passive operator on final incident fields.
        # Charge the residual mismatch separately in the ledger.
        before, after = faces(incoming), faces(returned)
        item = dict(incident_W=[_power(v) for v in before], outgoing_W=[_power(v) for v in after],
                    deficit_W=_power(before)-_power(after),
                    shadowed_coplanar_pixels=int(sum(~a["owned"])))
        if samples:
            item.update(incident_sqrt_W=_pairs(before), outgoing_sqrt_W=_pairs(after))
        if "angular" in a:
            item["directional"] = True
            # Different angular channels collapse onto the same pixel. Their
            # interference can mimic gain even with passive ray coefficients.
            apparent_gain |= _power(after) > (1+1e-10)*_power(before)
        surfaces.append(item)
    a = np.concatenate(received)
    if network is not None:
        base["native"] = port_load.trace(network=network["link"], outgoing=_pairs(a), **reg)
    external_end = external[-1]["pixels"].stop
    total = _power(emitted)
    captured = _power(incoming)
    returned_W = _power(returned[:external_end])
    sent = _power(emitted[:external_end])
    return dict(base, windows=rows, screens=surfaces, emitted_W=sent, received=_pairs(a),
                status="unresolved_interception" if captured > total*(1+1e-10)
                else "unresolved_angular_gain" if apparent_gain else "solved",
                screen_deficit_W=sum(x["deficit_W"] for x in surfaces),
                net_drive_W=sent-returned_W, unreturned_W=_power(a)-returned_W,
                uncaptured_W=total-captured,
                driven_intercept_fraction=captured/total if total else None,
                closure_delta_W=_power(returned[external_end:])-_power(emitted[external_end:]))
