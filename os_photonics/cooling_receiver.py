"""Mean temperatures after abruptly switching off a steady heat load."""


def _basis(boxes, n):
    import numpy as np
    from .thermal_receiver import _lateral

    x, y = _lateral(boxes, n).transpose(1, 0, 2)
    z = boxes[:, 2]
    depth = (np.sin(np.pi*z.mean(axis=1)[:, None]*(n+.5))
             * np.sinc((z[:, 1]-z[:, 0])[:, None]*(n+.5)/2))
    return x, y, depth


def response(*, length_m, conductivity_W_mK, capacity_J_m3K,
             sources_m, receivers_m, order, time_s, clock_radius=0., duration_s=0.):
    """K/W per pre-switch power, one row per receiver, one column per source.

    Uniform boxes in [0,L]^3. Bath at z=0, all other faces insulated.
    At positive time_s after steady heating stops, start a box exposure
    lasting duration_s. Zero duration gives an instantaneous reading.
    Clock uncertainty changes the start time only.
    Tail bounds cover series truncation only. For 0 < clock_radius < 1
    also return the derivative for a fractional change in time and
    a bound on the coefficient multiplying its square. Use clock_tail_K_W
    instead of tail_K_W at perturbed times.
    """
    import numpy as np
    from .thermal_receiver import _intervals

    if (not 0 <= clock_radius < 1 or not 0 <= duration_s < np.inf
            or not all(0 < v < np.inf for v in (length_m, conductivity_W_mK, capacity_J_m3K, time_s))
            or type(order) is not int or order < 1):
        raise ValueError("invalid thermal cube, time or order")
    src = _intervals(sources_m, length_m)
    rec = _intervals(receivers_m, length_m)
    scale = length_m*conductivity_W_mK
    theta = (conductivity_W_mK/capacity_J_m3K)*(time_s/length_m)/length_m
    if not 0 < theta < np.inf or not 0 < scale < np.inf:
        raise ArithmeticError("unresolved thermal scale")
    n = np.arange(order, dtype=float)
    sq = np.pi**2*(n[:, None, None]**2+n[None, :, None]**2+(n+.5)**2)
    weights = np.where(n == 0, 1., 2.)
    kernel = (2*weights[:, None, None]*weights[None, :, None]*np.exp(-theta*sq))/sq
    exposure = 1.
    if duration_s:
        v = (conductivity_W_mK/capacity_J_m3K)*(duration_s/length_m)/length_m*sq
        if not np.isfinite(v).all() or np.any(v <= 0):
            raise ArithmeticError("unresolved exposure")
        exposure = -np.expm1(-v)/v
        kernel *= exposure
    fs = _basis(src, n)

    def integrate(coefficients, absolute=False):
        result = np.empty((len(rec), len(src)))
        for i, row in enumerate(zip(*_basis(rec, n))):
            x, y, z = [abs(u*v) if absolute else u*v for u, v in zip(fs, row)]
            result[i] = np.einsum("ijk,ai,aj,ak->a", coefficients, x, y, z, optimize=True)/scale
        if not np.isfinite(result).all():
            raise ArithmeticError("unresolved response")
        return result

    def tail(t):
        # Shell max(i,j,k)=m has <=7m² terms for m>=1, each bounded by
        # 8 exp(-t m²)/(pi² m²). Ratios decrease from shell order.
        bound = (56/np.pi**2)*np.exp(-t*order**2)/(-np.expm1(-t*(2*order+1)))/scale
        if not 0 < bound < np.inf:
            raise ArithmeticError("unresolved thermal tail")
        return np.full((len(rec), len(src)), bound)

    out = dict(response_K_W=integrate(kernel), tail_K_W=tail(theta*np.pi**2))
    if clock_radius:
        u = theta*sq
        # Half of maximum second derivative at earliest time. Avoid
        # multiplying a potentially underflowed kernel by exp(+radius*u).
        second = weights[:, None, None]*weights[None, :, None]*np.exp(-(1-clock_radius)*u)*u**2/sq
        out.update(clock_slope_K_W=integrate(-u*kernel),
                   clock_quadratic_K_W=integrate(second*exposure, True),
                   clock_tail_K_W=tail((1-clock_radius)*theta*np.pi**2))
    return out


def solve(*, source, power_W, gates, **geometry):
    """Return synthetic mean rises and tail sensitivities per exposure."""
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency", package=exc.name, gates=[])
    if not isinstance(source, str) or not source.strip() or not gates:
        raise ValueError("supply a source description and gates")
    p = np.asarray(power_W, float)
    if (p.shape != (len(geometry["sources_m"]),) or not np.isfinite(p).all()
            or np.any(p < 0)):
        raise ValueError("use one nonnegative power per source")
    rows = []
    for gate in gates:
        if not isinstance(gate, dict) or set(gate) != {"time_s", "duration_s"}:
            raise ValueError("a gate needs time_s and duration_s")
        data = response(**geometry, **gate)
        values = {key.replace("_K_W", "_K"): array@p for key, array in data.items()}
        if not all(np.isfinite(v).all() for v in values.values()):
            raise ArithmeticError("nonfinite readout")
        rows.append(dict(**gate, **{key: v.tolist() for key, v in values.items()}))
    return dict(status="computed", source=source, power_W=p.tolist(), geometry=geometry,
                gates=rows)


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
