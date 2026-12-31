"""Projected rectangular averages and conservative layer heat transfer."""

import numpy as np

from .space_guide import _real


def _edges(values):
    edges = _real(values, (len(values),))
    if len(edges) < 2 or np.any(np.diff(edges) <= 0):
        raise ValueError("need increasing grid edges")
    return edges


def _overlap(n, pitch, edges):
    source = (np.arange(n+1)-n/2)*pitch
    lo = np.maximum(edges[:-1, None], source[:-1])
    hi = np.minimum(edges[1:, None], source[1:])
    return np.maximum(hi-lo, 0)/pitch, (hi+lo)/2, (source[1:]+source[:-1])/2


def _weights(shape, pitch, x_edges_nm, y_edges_nm):
    ny, nx = shape
    x, y = _edges(x_edges_nm), _edges(y_edges_nm)
    wx, mx, sx = _overlap(nx, pitch, x)
    wy, my, sy = _overlap(ny, pitch, y)
    coverage = np.outer(wy.sum(0), wx.sum(0))
    return x, y, wx, wy, mx, my, sx, sy, coverage


def map_heat(*, layer_cell_J, pitch_nm, duration_s, x_edges_nm, y_edges_nm):
    """Transfer integrated J per projected optical cell, retaining first moments."""
    shape = np.shape(layer_cell_J)
    if len(shape) != 3 or min(shape) < 1:
        raise ValueError("need positive layer, row and column counts")
    energy = _real(layer_cell_J, shape)
    pitch, duration = _real([pitch_nm, duration_s], (2,))
    if min(pitch, duration) <= 0:
        raise ValueError("need positive pitch and duration")
    x, y, wx, wy, mx, my, sx, sy, cov = _weights(shape[1:], pitch, x_edges_nm, y_edges_nm)
    area = np.outer(np.diff(y), np.diff(x))
    target_cov = np.outer(wy.sum(1), wx.sum(1))*pitch**2/area
    mapped = wy@energy@wx.T
    moment_x = wy@energy@(wx*mx).T
    moment_y = (wy*my)@energy@wx.T

    def centroid(e, ex, ey):
        return [None if a.sum() <= 0 else [b.sum()/a.sum(), c.sum()/a.sum()]
                for a, b, c in zip(e, ex, ey)]

    return dict(x_edges_nm=x.tolist(), y_edges_nm=y.tolist(), duration_s=duration,
                source_coverage=cov.tolist(), target_coverage=target_cov.tolist(),
                layer_J=energy.sum((1, 2)).tolist(), layer_cell_J=mapped.tolist(),
                layer_clipped_J=(energy*np.maximum(1-cov, 0)).sum((1, 2)).tolist(),
                layer_cell_W=(mapped/duration).tolist(),
                layer_cell_moment_xy_J_nm=np.stack((moment_x, moment_y), -1).tolist(),
                layer_cell_W_m2=(mapped/duration/(area*1e-18)).tolist(),
                source_centroid_xy_nm=centroid(energy, energy*sx, energy*sy[:, None]),
                retained_centroid_xy_nm=centroid(mapped, moment_x, moment_y),
                cell_center_centroid_xy_nm=centroid(
                    mapped, mapped*((x[1:]+x[:-1])/2), mapped*((y[1:]+y[:-1])/2)[:, None]))


def state_on_grid(shape, pitch, layers, *, x_edges_nm, y_edges_nm,
                  sag_nm=None, temperature_K=None):
    """Average prescribed stationary face data. No padding at uncovered edges."""
    x, y, wx, wy, _, _, _, _, cov = _weights(shape, pitch, x_edges_nm, y_edges_nm)
    dims = (len(y)-1, len(x)-1)
    if sag_nm is None and temperature_K is None:
        raise ValueError("need sag or temperature map")
    out = dict(coverage=cov.tolist())
    if np.any(cov < 1-1e-10):
        return out
    if sag_nm is not None:
        out["sag_nm"] = (wy.T@_real(sag_nm, dims)@wx/cov).tolist()
    if temperature_K is not None:
        temp = _real(temperature_K, (layers, *dims))
        if np.any(temp <= 0):
            raise ValueError("need positive temperatures")
        out["temperature_K"] = (wy.T@temp@wx/cov).tolist()
    return out


def _prepare(*, state, layer_cell_J, pitch_nm, duration_s, capacity_J_K,
                 links=(), bath_K=None, bath_W_K=None, sag_nm_K=None):
    """Implicit thermal network on the layer grid, with local axial compliance."""

    grid = {k:state[k] for k in ("x_edges_nm", "y_edges_nm")}
    transfer = map_heat(layer_cell_J=layer_cell_J, pitch_nm=pitch_nm,
                        duration_s=duration_s, **grid)
    if np.min(transfer["source_coverage"]) < 1-1e-10:
        raise ValueError("thermal feedback needs complete optical coverage")
    heat = np.asarray(transfer["layer_cell_J"])
    shape = heat.shape
    temp = _real(state["temperature_K"], shape)
    cap = _real(capacity_J_K, shape)
    if np.any(cap <= 0) or np.any(temp <= 0):
        raise ValueError("need positive heat capacity and temperature")
    if (bath_K is None) != (bath_W_K is None):
        raise ValueError("give both bath temperature and conductances")
    bath = temp if bath_K is None else _real(bath_K, ())
    g = np.zeros(shape) if bath_W_K is None else _real(bath_W_K, shape)
    if np.any(bath <= 0) or np.any(g < 0):
        raise ValueError("invalid thermal bath")
    edges = []
    for i, j, value in links:
        w = float(_real(value, ()))
        if (any(type(k) is not int or not 0 <= k < heat.size for k in (i, j))
                or i == j or w < 0):
            raise ValueError("invalid thermal link")
        edges.extend(((i, j, -w), (j, i, -w), (i, i, w), (j, j, w)))
    return dict(temp=temp, cap=cap, g=g, bath=bath, heat=heat, edges=edges,
                state=state, transfer=transfer, sag_nm_K=sag_nm_K)


def thermal_network(*, nodes, pitch_nm, duration_s, cross_links=()):
    """Implicit solve for multiple faces with arbitrary grid shapes and contacts."""
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import spsolve

    blocks, offsets, edges = {}, {}, []
    size = 0
    for node in nodes:
        index = node["face"]
        if type(index) is not int or index < 0 or index in blocks:
            raise ValueError("need distinct nonnegative face numbers")
        block = _prepare(state=node["state"], layer_cell_J=node["layer_cell_J"],
                         pitch_nm=pitch_nm, duration_s=duration_s, **node["network"])
        blocks[index] = block
        offsets[index] = size
        edges.extend((size+i, size+j, w) for i, j, w in block["edges"])
        size += block["heat"].size
    if not size:
        raise ValueError("empty network")
    def addr(face, cell):
        if (type(face) is not int or face not in blocks or type(cell) is not int
                or not 0 <= cell < blocks[face]["heat"].size):
            raise ValueError("invalid contact endpoint")
        return offsets[face]+cell
    contacts = []
    for a, u, b, v, value in cross_links:
        i, j = addr(a, u), addr(b, v)
        w = float(_real(value, ()))
        if a == b or w < 0:
            raise ValueError("need distinct faces and nonnegative conductance")
        edges.extend(((i, j, -w), (j, i, -w), (i, i, w), (j, j, w)))
        contacts.append((a, b, i, j, w))
    def vector(key):
        return np.concatenate([block[key].ravel() for block in blocks.values()])
    g, heat, temp, cap = map(vector, ("g", "heat", "temp", "cap"))
    conductance = diags(g)
    if edges:
        ii, jj, data = zip(*edges)
        conductance = conductance+coo_matrix((data, (ii, jj)), shape=conductance.shape)
    matrix = diags(cap)+duration_s*conductance
    bath = np.concatenate([(block["bath"]*block["g"]).ravel() for block in blocks.values()])
    # Solve for the increment to retain small pulses at a large offset.
    delta = spsolve(matrix.tocsr(), heat+duration_s*(bath-conductance@temp))
    new = temp+delta
    if np.any(new <= 0) or not np.isfinite(new).all():
        raise ValueError("thermal step unresolved")
    sent, flux = dict.fromkeys(blocks, 0.), []
    for a, b, i, j, w in contacts:
        q = duration_s*w*(new[i]-new[j])
        sent[a] += q
        sent[b] -= q
        flux.append(q)
    updates = []
    for index, block in blocks.items():
        state, heat = block["state"], block["heat"]
        shape, start = heat.shape, offsets[index]
        d = delta[start:start+heat.size].reshape(shape)
        t = block["temp"]+d
        updated = dict(state, temperature_K=t.tolist())
        if block["sag_nm_K"] is not None:
            sag = _real(state.get("sag_nm", np.zeros(shape[1:])), shape[1:])
            updated["sag_nm"] = (sag+(_real(block["sag_nm_K"], shape)*d).sum(0)).tolist()
        stored = np.sum(block["cap"]*d)
        leak = duration_s*np.sum(block["g"]*(t-block["bath"]))
        updates.append(dict(face=index, state=updated, transfer=block["transfer"],
                            stored_change_J=stored, to_bath_J=leak, to_faces_J=sent[index],
                            residual_J=heat.sum()-stored-leak-sent[index]))
    return dict(thermal=updates, cross_link_J=flux)


def thermal_step(*, state, layer_cell_J, pitch_nm, duration_s, capacity_J_K,
                 links=(), bath_K=None, bath_W_K=None, sag_nm_K=None):
    """Implicit thermal network on the layer grid, with local axial compliance."""
    network = dict(capacity_J_K=capacity_J_K, links=links, bath_K=bath_K,
                   bath_W_K=bath_W_K, sag_nm_K=sag_nm_K)
    node = dict(face=0, state=state, layer_cell_J=layer_cell_J, network=network)
    update = thermal_network(nodes=[node], pitch_nm=pitch_nm, duration_s=duration_s)["thermal"][0]
    return {k:v for k, v in update.items() if k not in ("face", "to_faces_J")}
