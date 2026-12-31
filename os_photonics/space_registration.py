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
