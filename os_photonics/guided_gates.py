"""Finite rectangular exposures and a shared-clock exclusion test."""
from math import pi

from .film_loads import _finite, _vector


def _gates(fringe, port, windows):
    import numpy as np

    if (port not in ("dark", "bright", "rejected") or not isinstance(windows, (tuple, list))
            or not windows or any(not _vector(w, 2) or w[0] >= w[1] for w in windows)):
        raise ValueError("need a port and increasing exposure endpoints in cycles")
    signal = fringe[port]
    coefficients = np.asarray(signal["peak"], complex)
    dc = signal["dc"]
    tail = fringe["port_tail"]["dc"]*(2 if port == "rejected" else 1)
    if (coefficients.shape != (2*fringe["sidebands"],) or not np.isfinite(coefficients).all()
            or not _finite(dc) or not np.isfinite(tail) or tail < 0):
        raise ValueError("request all power harmonics through twice the field sideband order")
    start, end = np.asarray(windows, float).T
    orders = np.arange(1, len(coefficients)+1)
    weighted = coefficients*np.sinc(np.outer(end-start, orders))
    centered = weighted*np.exp(1j*pi*np.outer(start+end, orders))
    if not np.isfinite(centered).all():
        raise ValueError("nonfinite exposure coefficients")
    return dc, centered, orders, tail


def gate_means(*, fringe, port, windows, offset=0.):
    """Return mean port fractions and field tail allowance for a known time shift in cycles."""
    import numpy as np

    if not _finite(offset):
        raise ValueError("need finite clock offset")
    dc, centered, orders, tail = _gates(fringe, port, windows)
    means = dc+(centered @ np.exp(2j*pi*orders*offset)).real
    if not np.isfinite(means).all():
        raise ValueError("nonfinite exposure means")
    return dict(fraction=means.tolist(), absolute_tail=float(tail))


def clock_regions(*, fringe, channels, offset_cycles, subdivisions):
    """Find clock subintervals not excluded by simultaneous fraction intervals.

    channels maps port names to windows, intervals, additive leakage limits
    and absolute_error. All channels share one additive phase in cycles.
    Empty output excludes the model under the supplied error assumptions.
    Surviving intervals are outer estimates, not confirmed solutions.
    """
    import numpy as np

    if (not isinstance(channels, dict) or not channels or type(subdivisions) is not int
            or subdivisions < 1 or not _vector(offset_cycles, 2) or offset_cycles[0] > offset_cycles[1]):
        raise ValueError("need channels, positive subdivisions and ordered offset bounds")
    edges = np.linspace(*offset_cycles, subdivisions+1)
    mids = (edges[1:]+edges[:-1])/2
    keep = np.ones(subdivisions, bool)
    for port, data in channels.items():
        dc, centered, orders, tail = _gates(fringe, port, data["windows"])
        intervals, leakage, error = data["intervals"], data["leakage"], data["absolute_error"]
        if (not _vector(leakage, 2) or not 0 <= leakage[0] <= leakage[1]
                or not _finite(error) or error < 0 or len(intervals) != len(centered)
                or any(not _vector(v, 2) or not 0 <= v[0] <= v[1] for v in intervals)):
            raise ValueError("need one nonnegative interval per gate and bounded leakage and error")
        values = dc+(np.exp(2j*pi*np.outer(mids, orders)) @ centered.T).real
        slope = abs(centered) @ (2*pi*orders)
        radius = error+tail+np.outer(np.diff(edges)/2, slope)
        if not np.isfinite(values).all() or not np.isfinite(radius).all():
            raise ValueError("nonfinite timing envelope")
        low, high = np.asarray(intervals).T
        keep &= ((values-radius+leakage[0] <= high) & (values+radius+leakage[1] >= low)).all(axis=1)
    indices = np.flatnonzero(np.diff(np.r_[False, keep, False]))
    return edges[indices].reshape(-1, 2).tolist()
