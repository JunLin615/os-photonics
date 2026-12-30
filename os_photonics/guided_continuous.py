"""Outer bounds on heat density moments from uniform-face thermal harmonics."""
from .film_loads import _finite
from .guided_cap import cap_response
from .guided_feedback import thermal_matrix
from .guided_depth import _solve


def sheet_grid(*, thermal, peak_W, frequency_Hz, segments):
    """Uniform cap sheet responses in K and maximum linear interpolation error.

    Rows are equal cell means from the exposed side inward. Columns
    include both faces, with every cell interface on the grid.
    """
    import numpy as np
    count = thermal["count"]
    if (type(segments) is not int or segments < 2 or segments % 2
            or type(count) is not int or count < 1 or segments % count
            or not _finite(peak_W) or peak_W <= 0):
        raise ValueError("need positive peak watts and an even grid containing all cell boundaries")
    thermal_matrix(**thermal, frequency_Hz=frequency_Hz)
    cap = thermal["cap"]
    h, k, c = (thermal[key] for key in ("height_m", "conductivity_W_mK", "capacity_J_m3K"))
    d, kf, cf = (cap[key] for key in ("thickness_m", "conductivity_W_mK", "capacity_J_m3K"))
    w = 2*float(np.pi)*frequency_Hz
    a = h*np.sqrt(1j*w*c/k)
    scale = peak_W/thermal["area_m2"]
    values = []
    for z in np.linspace(0., d, segments+1):
        r = cap_response(**cap, support_argument=a, support_resistance=h/k, lateral_per_m2=0.,
                         omega=w, slices=count, source_depth_m=float(z))
        values.append(list(r["slices_m2K_W"]))
    # Reciprocity gives cell-uniform forcing in the source coordinate.
    # For a DC unit flux the surface temperature dominates every source.
    resistance = h/k+cap["contact_m2K_W"]+d/kf
    curvature = scale*(d*d*w*cf*resistance+d*count)/kf
    return dict(heat_K=scale*np.asarray(values).T, error_K=curvature/(8*segments**2))


def continuous_depth(*, source, thermal, peak_W, frequencies_Hz, observed_K, error_K,
                     density_cap, segments, tangents):
    """Enclose outer share and depth for a common normalized density.

    Inputs are peak cell temperature phasors, exp(+i Omega t), with
    independent componentwise error allowances. The cap is per unit
    normalized depth. Bounded relaxation does not imply feasibility.
    """
    import numpy as np
    y, eps = np.asarray(observed_K), np.asarray(error_K)
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(frequencies_Hz, (tuple, list)) or not frequencies_Hz
            or not all(_finite(f) and f >= 0 for f in frequencies_Hz)
            or y.shape != (len(frequencies_Hz), thermal["count"]) or y.dtype.kind not in "fiuc"
            or eps.shape != y.shape or eps.dtype.kind not in "fiu" or np.any(eps < 0)
            or not np.isfinite(y).all() or not np.isfinite(eps).all()
            or not _finite(density_cap) or density_cap < 1 or type(tangents) is not int or tangents < 1):
        raise ValueError("check source, observations, frequency list, cap and tangent count")
    grids = [sheet_grid(thermal=thermal, peak_W=peak_W, frequency_Hz=f, segments=segments)
             for f in frequencies_Hz]
    columns = np.arange(segments)[:, None]+[0, 1]
    h = np.vstack([r["heat_K"] for r in grids])[:, columns.ravel()]
    margin = np.array([r["error_K"] for r in grids])
    tol = (eps+margin[:, None]).ravel()
    origin = h.mean(axis=1)
    a, b = h-origin[:, None], y.ravel()-origin
    scale = np.maximum(np.maximum(abs(a).max(axis=1), abs(b)), tol)
    scale[scale == 0] = 1.
    a, b, tol = a/scale[:, None], b/scale, tol/scale
    rows = [a.real, -a.real, a.imag, -a.imag]
    rhs = [b.real+tol, -b.real+tol, b.imag+tol, -b.imag+tol]

    # Variable pair L,R is the integral of the two endpoint hats.
    # For mass m=L+R and local capacity c, each hat integral is at
    # least m^2/(2c), by filling against its zero end first.
    c = density_cap/segments
    n = 2*segments
    unit = np.eye(n)
    mass = np.repeat(np.eye(segments), 2, axis=1)
    for lam in np.arange(1, tangents+1)/tangents:
        rows.append(lam*np.repeat(mass, 2, axis=0)-unit)
        rhs.append(np.full(n, c*lam**2/2))
    r = _solve(source, np.vstack(rows), np.concatenate(rhs), np.zeros(n), np.full(n, c/2), n,
               np.arange(n) < segments, columns.ravel()/segments)
    if r["status"] == "bounded":
        # LP optimizers need not correspond to a density.
        for name in ("outer_half", "depth"):
            r[name].pop("witnesses")
        r["status"] = "outer"
    return dict(r, interpolation_K=margin.tolist())


def depth_witnesses(*, source, thermal, peak_W, frequencies_Hz, observed_K, error_K,
                    density_cap, segments, reserve):
    """Find admissible piecewise constant profiles by reciprocal volume loads.

    Reserve a fraction of each component budget for candidate replay.
    Missing candidates never imply infeasibility of the continuous family.
    """
    import numpy as np
    from .guided_depth import depth_intervals

    y, eps = np.asarray(observed_K), np.asarray(error_K)
    if (not isinstance(source, str) or not source.strip()
            or not isinstance(frequencies_Hz, (tuple, list)) or not frequencies_Hz
            or not all(_finite(f) and f >= 0 for f in frequencies_Hz)
            or y.shape != (len(frequencies_Hz), thermal["count"]) or y.dtype.kind not in "fiuc"
            or eps.shape != y.shape or eps.dtype.kind not in "fiu" or np.any(eps < 0)
            or not np.isfinite(y).all() or not np.isfinite(eps).all()
            or not _finite(density_cap) or density_cap < 1 or type(segments) is not int
            or segments < 2 or segments % 2 or not _finite(peak_W) or peak_W <= 0
            or not _finite(reserve) or not 0 <= reserve < 1):
        raise ValueError("check source, observations, peak heat, frequency list, cap, grid and reserve")
    count = thermal["count"]
    thermal_matrix(**thermal, frequency_Hz=0.)
    h, k, c = (thermal[key] for key in ("height_m", "conductivity_W_mK", "capacity_J_m3K"))

    def response(f, powers, slices):
        w = 2*float(np.pi)*f
        r = cap_response(**thermal["cap"], support_argument=h*np.sqrt(1j*w*c/k),
                         support_resistance=h/k, lateral_per_m2=0., omega=w,
                         source_fractions=powers.tolist(), slices=slices)
        return peak_W/thermal["area_m2"]*np.array(list(r["slices_m2K_W"]))

    heat = np.array([response(f, p, segments) for f in frequencies_Hz for p in np.eye(count)])
    cap = min(1., density_cap/segments)
    if density_cap == 1.:
        # A saturated unit cap leaves just the uniform profile.
        candidate = dict(fractions=[cap]*segments)
        lp = {key: dict(witnesses=[candidate, candidate]) for key in ("outer_half", "depth")}
    else:
        lp = depth_intervals(source=source, observed=y.ravel(), heat=heat,
                             force=np.empty((y.size, 0)), force_ranges=np.empty((0, 2)),
                             upper=[cap]*segments, error=(1-reserve)*eps.ravel())
        if lp["status"] != "bounded":
            return dict(source=source, status="unresolved")

    def replay(candidate):
        p = np.clip(candidate["fractions"], 0., cap)
        # Restore any lost unit mass using room at the least-loaded cell.
        delta = 1.-p.sum()
        j = p.argmin() if delta > 0 else p.argmax()
        if density_cap > 1.:
            p[j] += delta
        if min(p) < 0 or max(p) > cap or abs(p.sum()-1) > 1e-13:
            return None
        predicted = np.array([response(f, p, count) for f in frequencies_Hz])
        diff = predicted-y
        error = np.maximum(abs(diff.real), abs(diff.imag))
        if not np.isfinite(error).all() or np.any(error > eps):
            return None
        return dict(fractions=p.tolist(), outer_half=float(p[:segments//2].sum()),
                    depth=float(p @ ((np.arange(segments)+.5)/segments)),
                    max_error_K=float(error.max()))

    result = dict(source=source, status="witnessed")
    for name in ("outer_half", "depth"):
        pair = [replay(candidate) for candidate in lp[name]["witnesses"]]
        if any(r is None for r in pair):
            result["status"] = "unresolved"
        else:
            pair.sort(key=lambda row: row[name])
            result[name] = dict(interval=[r[name] for r in pair], witnesses=pair)
    return result
