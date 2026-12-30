"""Aggregate optical quadrature powers before applying thermal gate kernels."""


def reset_weight(decay, span):
    """Normalized first-order reset readout. Inputs are rate*width and width/tau."""
    import numpy as np
    x = np.asarray(decay, float)
    if not np.all((span > 0) & (span < np.inf)) or not np.all((x >= 0) & (x < np.inf)):
        raise ArithmeticError("unresolved detector scale")
    delta = abs(x-span)
    ratio = np.divide(-np.expm1(-delta), delta, out=np.ones_like(delta), where=delta != 0)
    return np.exp(-np.minimum(x, span))*(ratio*(span/(-np.expm1(-span))))


def observe(*, points_m, power_W, receivers_m, gates, length_m,
            capacity_J_m3K, conductivity_W_mK, order, history=None, offsets_s=None, reset_tau_s=None,
            widths_m=None):
    """Return gate-by-receiver arrays in K for point samples in [0,L]^3.

    Optional widths_m turns each point into a centered uniform box of the same power.
    As in cooling_receiver, start at steady state and switch off all
    powers at time zero. gates has rows (start, duration) in seconds.
    Alternatively history rows (near_s, far_s, multiplier) apply the
    source from -far_s to -near_s starting from the bath. Nonnegative
    offsets_s delay individual receivers relative to each gate start.
    reset_tau_s optionally selects a normalized exponential gate.
    The shell bound excludes quadrature and floating point errors.
    """
    import numpy as np
    from .thermal_receiver import _intervals

    if (not all(0 < v < np.inf for v in (length_m, capacity_J_m3K, conductivity_W_mK))
            or type(order) is not int or order < 1):
        raise ValueError("invalid cube or order")
    p, w, t = [np.asarray(v, float) for v in (points_m, power_W, gates)]
    if (w.ndim != 1 or w.size < 1 or p.shape != (w.size, 3) or np.any(w < 0)
            or not np.isfinite(w.sum()) or not np.all((p >= 0) & (p <= length_m))
            or t.ndim != 2 or not len(t) or t.shape[1] != 2 or not np.isfinite(t).all()
            or np.any(t[:, 0] <= 0) or np.any(t[:, 1] < 0)):
        raise ValueError("expected covered points, powers and positive-start gates")
    if widths_m is not None:
        widths = np.asarray(widths_m, float)
        if (widths.shape != p.shape or not np.all((widths > 0) & (widths <= length_m))
                or np.any(p < widths/2) or np.any(p+widths/2 > np.nextafter(length_m, np.inf))):
            raise ValueError("expected positive widths for covered source boxes")
    if reset_tau_s is not None and not 0 < reset_tau_s < np.inf:
        raise ValueError("expected positive detector time constant")
    rec = _intervals(receivers_m, length_m)
    if history is not None:
        pulses = np.asarray(history, float)
        if (pulses.ndim != 2 or not len(pulses) or pulses.shape[1] != 3
                or not np.isfinite(pulses).all() or np.any(pulses < 0)
                or np.any(pulses[:, 1] <= pulses[:, 0])):
            raise ValueError("expected (near_s, far_s, multiplier) pulses")
    if offsets_s is not None:
        offsets = np.asarray(offsets_s, float)
        if offsets.shape != (len(rec),) or not np.all((offsets >= 0) & (offsets < np.inf)):
            raise ValueError("expected one nonnegative delay per receiver")
    n = np.arange(order, dtype=float)
    wave = np.pi*np.array([n, n, n+.5])
    # Accumulate the source moments in bounded chunks, reusing them at
    # all gates. The lateral product forms the rows for a depth transform.
    moments = np.zeros((order*order, order))
    for first in range(0, len(p), 256):
        sample = slice(first, first+256)
        x, y, z = (p[sample]/length_m).T[..., None]*wave[:, None, :]
        fx, fy, fz = np.cos(x), np.cos(y), np.sin(z)
        if widths_m is not None:
            sx, sy, sz = np.sinc((widths[sample]/length_m).T[..., None]*wave[:, None, :]/(2*np.pi))
            fx *= sx
            fy *= sy
            fz *= sz
        xy = fx[:, :, None]*fy[:, None, :]
        moments += xy.reshape(len(x), -1).T@(w[sample, None]*fz)
    q2 = wave**2
    q = q2[0, :, None, None]+q2[1, None, :, None]+q2[2]
    # Independent interval integrals via endpoint antiderivatives.
    lo, hi = rec[..., 0, None], rec[..., 1, None]
    lateral = np.ones((len(rec), 2, order))
    k = wave[:2, 1:]
    lateral[:, :, 1:] = 2*(np.sin(hi[:, :2]*k)-np.sin(lo[:, :2]*k))/((hi-lo)[:, :2]*k)
    depth = 2*(np.cos(lo[:, 2]*wave[2])-np.cos(hi[:, 2]*wave[2]))/((hi-lo)[:, 2]*wave[2])

    def scaled(seconds):
        value = (conductivity_W_mK/capacity_J_m3K)*(seconds/length_m)/length_m
        if not np.isfinite(value).all() or np.any((value == 0) & (seconds > 0)):
            raise ArithmeticError("unresolved time scale")
        return value

    theta = scaled(t)
    gain = 1.
    if history is not None:
        gain = pulses[:, 2].sum()
        factor = np.zeros_like(q)
        for near, far, level in pulses:
            factor += level*np.exp(-scaled(near)*q)*(-np.expm1(-scaled(far-near)*q))
        moments *= factor.reshape(moments.shape)
    if offsets_s is not None:
        # The extra delay factor splits into the three spatial axes.
        delay = scaled(offsets)[:, None]
        lateral *= np.exp(-delay[:, None]*q2[:2])
        depth *= np.exp(-delay*q2[2])
    result = np.empty((len(t), len(rec)))
    tail = np.empty_like(result)
    scale = length_m*conductivity_W_mK
    for i, (start, width) in enumerate(theta):
        energy = moments.reshape(q.shape)*np.exp(-start*q)/(q*scale)
        if width and reset_tau_s is not None:
            energy *= reset_weight(width*q, t[i, 1]/reset_tau_s)
        elif width:
            energy *= -np.expm1(-width*q)/(width*q)
        result[i] = np.einsum("ijk,ai,aj,ak->a", energy, lateral[:, 0], lateral[:, 1],
                              depth, optimize=True)
        z = start*np.pi**2
        tail[i] = (56/np.pi**2)*np.exp(max(-700., -z*order**2))/(-np.expm1(-z*(2*order+1)))*w.sum()/scale*gain
    if (not np.isfinite(result).all() or not np.isfinite(tail).all()
            or (w.sum() > 0 and gain > 0 and np.any(tail <= 0))):
        raise ArithmeticError("unresolved cooling result")
    return dict(rise_K=result, tail_K=tail)


def track(*, gates, activation_s, initial_K, tau_s, **geometry):
    """Continuous one-pole state at gate ends, including gaps since activation.

    Each receiver's offset translates activation and all its gates together.
    initial_K gives the detector rise at activation, treated as exact.
    """
    import numpy as np
    windows = np.asarray(gates, float)
    initial = np.asarray(initial_K, float)
    if (not 0 < activation_s < np.inf or not 0 < tau_s < np.inf
            or windows.ndim != 2 or windows.shape[1] != 2 or not len(windows)
            or not np.all(windows[:, 0] >= activation_s) or not np.all(windows[:, 1] >= 0)
            or initial.shape != (len(geometry["receivers_m"]),)
            or not np.isfinite(initial).all() or "reset_tau_s" in geometry):
        raise ValueError("invalid tracking protocol or conflicting reset")
    elapsed = windows[:, 0]-activation_s+windows[:, 1]
    spans = np.column_stack((np.full_like(elapsed, activation_s), elapsed))
    out = observe(gates=spans, reset_tau_s=tau_s, **geometry)
    z = elapsed[:, None]/tau_s
    mass = -np.expm1(-z)
    value = np.exp(-z)*initial+mass*out["rise_K"]
    if not np.isfinite(value).all():
        raise ArithmeticError("unresolved detector state")
    return dict(rise_K=value, tail_K=mass*out["tail_K"])


def solve(*, source, points_m, power_W, gates, tracking=None, **geometry):
    """JSON-ready point readout with gate times and total heat input."""
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package=exc.name, gates=[])
    if not isinstance(source, str) or not source.strip():
        raise ValueError("supply a source description")
    args = dict(points_m=points_m, power_W=power_W, gates=gates, **geometry)
    if tracking is None:
        out = observe(**args)
    else:
        if set(tracking) != {"activation_s", "initial_K", "tau_s"}:
            raise ValueError("expected activation_s, initial_K, tau_s")
        out = track(**tracking, **args)
    total = np.sum(power_W, dtype=float)
    history = geometry.get("history")
    energy = None
    if history is not None:
        a, b, level = np.asarray(history, float).T
        energy = float(total*((b-a)@level))
        if not np.isfinite(energy):
            raise ArithmeticError("unresolved energy")
    delays = geometry.get("offsets_s")
    offsets = np.asarray(delays, float) if delays is not None else np.zeros(len(geometry["receivers_m"]))
    starts = np.asarray(gates, float)[:, :1]+offsets
    if not np.isfinite(starts).all():
        raise ArithmeticError("unresolved start")
    rows = [dict(start_s=start.tolist(), duration_s=float(gate[1]),
                 rise_K=y.tolist(), tail_K=t.tolist())
            for start, gate, y, t in zip(starts, gates, out["rise_K"], out["tail_K"])]
    result = dict(status="computed", source=source, total_W=float(total), energy_J=energy, gates=rows)
    if geometry.get("widths_m") is not None:
        result["source_shape"] = "uniform_boxes"
    if geometry.get("reset_tau_s") is not None:
        result["reset_tau_s"] = geometry["reset_tau_s"]
    if tracking is not None:
        result["tracking"] = tracking
    return result


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
