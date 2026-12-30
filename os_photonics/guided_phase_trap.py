"""Uniform residual bounds for continuous depth and phase in a heated film."""
from .guided_depth_cycle import _grid, _thermal
from .guided_depth_trap import _profile, _source, _range, _waves, _depth
from .guided_depth_floquet import _loss


def _candidate(data, order, samples, cells, low, high, *, moment=False):
    """Propose absorption per watt. Accuracy is checked separately."""
    import numpy as np
    degree = 12
    d, transform, _ = _grid(degree)
    x = (1-np.cos(np.pi*np.arange(degree+1)/degree))/2
    index = np.minimum((len(low)*x).astype(int), len(low)-1)
    phases = 2*np.pi*np.arange(samples)/samples
    power = data["incident_W"]+data["peak_W"]*np.cos(phases)
    omega = 2*np.pi*data["frequency_Hz"]*np.arange(order+1)
    transfer = _thermal(data["thermal"], omega, d)[:, :degree+1]
    t = np.full((samples, degree+1), data["bath_K"])
    for _ in range(40):
        loss, _ = _loss(data["pump"], np.clip(t, low[index], high[index]), d, np.ones(samples))
        heating = np.fft.rfft(loss*power[:, None], axis=0, norm="forward")[:order+1]
        temp = (transfer @ heating[..., None])[..., 0]
        updated = data["bath_K"]+np.fft.irfft(temp, n=samples, axis=0, norm="forward")
        if abs(updated-t).max() < 1e-10:
            break
        t = updated
    mid = (np.arange(cells)+.5)/cells
    basis = np.cos(np.outer(np.arange(degree+1), np.arccos(1-2*mid)))
    harmonics = np.fft.rfft(loss, axis=0, norm="forward")[:order+1]
    q = harmonics @ transform.T @ basis/cells
    if moment:
        return q, harmonics @ d.T @ transform.T @ basis/cells
    return q


def _response(thermal, watts, frequency, *, decay=0.):
    """Edge phasors and within-cell linear interpolation errors for signed sources."""
    import numpy as np
    edges = np.zeros((len(watts), watts.shape[1]+1), complex)
    error = np.zeros(watts.shape[1])
    for j, source in enumerate(watts):
        for factor, part in [(1., source.real), (1j, source.imag)]:
            for sign in (1., -1.):
                q = np.maximum(0., sign*part)
                if not q.any():
                    continue
                _, wave, _, radius = _profile(thermal, q, j*frequency, decay=decay)
                edges[j] += sign*factor*wave
                error += radius*(2 if j else 1)
    return edges, error


def _optical(pump, temperature, *, tangent=False):
    """Absorbed fraction bounds for exact piecewise constant index at phase nodes."""
    import numpy as np
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    index = complex(*pump["n"])+slope*(temperature-pump["reference_K"])
    v, d, *terms = _waves(index.T[::-1], b, pump["substrate_n"], tangent=tangent)
    scale = abs(2*b/(1j*b*v-d))**2
    factor = b*(index**2).imag*scale[:, None]/index.shape[1]
    if tangent:
        mid, derivative, upper, prime = [t[::-1].T for t in terms]
        # Fundamental solution propagated from the rear, so negate the slope.
        value = factor*abs(mid)**2
        gradient = -2*factor*(mid.conj()*derivative).real
        curvature = 2*factor*(prime**2+(abs(index*b)*upper)**2)
        return value, gradient, curvature
    a, z = terms
    return factor*a[::-1].T**2, factor*z[::-1].T**2


def _variation(coeff, phases):
    """Distance to nearest sample for a real Fourier sum with positive-frequency coefficients."""
    import numpy as np
    return 2*np.pi/phases*(np.arange(len(coeff)) @ abs(coeff))


def _drive(mean, peak, weight):
    """Multiply a positive-frequency expansion by mean plus a signed cosine."""
    import numpy as np
    out = np.pad(weight*mean, [(0, 1)]+[(0, 0)]*(weight.ndim-1))
    out[1:] += .5*peak*weight
    if len(weight) > 1:
        out[:len(weight)-1] += .5*peak*weight[1:]
        out[0] += .5*peak*weight[1].conj()
    return out


def _linear_error(coeff, phases):
    """Uniform chord error on each full phase interval."""
    import numpy as np
    return (np.pi/phases)**2*(np.arange(len(coeff))**2 @ abs(coeff))


def _projection_gap(values, low, high):
    """Difference between projecting a chord and joining its projections."""
    import numpy as np
    other = np.roll(values, -1, axis=0)
    step = other-values
    origin = np.clip(values, low, high)
    change = np.roll(origin, -1, axis=0)-origin
    # The difference is piecewise linear and vanishes at both endpoints.
    gap = 0.
    for knot in (low, high):
        t = np.divide(knot-values, step, out=np.zeros_like(step), where=step != 0.)
        error = abs(knot-(origin+t*change))
        gap = max(gap, np.where((0. < t) & (t < 1.), error, 0.).max())
    return gap, abs(change).max()


def _audit(data, q, low, high, sensitivity, phases, *, details=False, curvature=None, slope=None):
    import numpy as np
    mean, peak = data["incident_W"], data["peak_W"]
    # Multiply by the drive without circular wraparound, retaining order+1.
    watts = _drive(mean, peak, q)
    edges, space = _response(data["thermal"], watts, data["frequency_Hz"])
    edges[0] += data["bath_K"]
    cell_count = q.shape[1]
    split = cell_count//len(low)
    a, z = low.repeat(split), high.repeat(split)
    temps = np.fft.irfft(edges, n=phases, axis=0, norm="forward")
    center = .5*(temps[:, 1:]+temps[:, :-1])
    # Each projected temperature differs from the piecewise constant node
    # profile by at most this radius. Projection is nonexpansive.
    half = .5*abs(np.diff(temps, axis=1)).max(axis=0)
    delta = _variation(edges, phases)
    slack = space+np.maximum(delta[:-1], delta[1:])
    width = max(half+slack)
    target = np.fft.irfft(q, n=phases, axis=0, norm="forward")
    if slope is not None:
        linear = np.fft.irfft(slope, n=phases, axis=0, norm="forward")
    err = np.zeros(cell_count)
    for start in range(0, phases, 64):
        block = slice(start, start+64)
        projected = np.clip(center[block], a, z)
        if slope is None:
            left, right = _optical(data["pump"], projected)
            mismatch = np.maximum(target[block]-left, right-target[block])
        else:
            value, gradient, second = _optical(data["pump"], projected, tangent=True)
            mismatch = (abs(target[block]-value)+abs(linear[block]-gradient)/(2*cell_count)
                        +second/(8*cell_count**2))
        err = np.maximum(err, mismatch.max(axis=0))
    if curvature is None:
        err += _variation(q, phases)+width*sensitivity.repeat(split)/split
    else:
        # Linear interpolation is taken before the optical solve. Bound
        # both the projection kink and the optical nonlinearity separately.
        kink, change = _projection_gap(center, a, z)
        chord = _linear_error(edges, phases)
        width = kink+np.max(space+half+np.maximum(chord[:-1], chord[1:]))
        nonlinear = width*sensitivity+change**2*curvature/8
        err += _linear_error(q, phases)+nonlinear.repeat(split)/split
    if slope is not None:
        err += _linear_error(slope, phases)/(2*cell_count)
    residual = np.max(_range(data["thermal"], err, data["frequency_Hz"], mean, peak)[1])
    low_edge, high_edge = temps.min(axis=0), temps.max(axis=0)
    lower = np.minimum(low_edge[:-1], low_edge[1:])
    upper = np.maximum(high_edge[:-1], high_edge[1:])
    margin = np.minimum(lower-a, z-upper)
    row = dict(residual_K=float(residual), sampled_margin_K=float(min(margin)),
                inner_margin_K=float(min(margin-slack)), front_K=float(high_edge[0]),
                phase_error_K=float(delta[0]), sample_radius_K=float(width))

    if details:
        return row, err, temps, slack
    return row


def _setup(data, cells, phases, order, samples, power_error=0.):
    if (not all(type(v) is int and v > 0 for v in (cells, phases, order, samples, data["segments"]))
            or cells % data["segments"] or phases <= 2*(order+1) or samples <= 2*order
            or data["frequency_Hz"] <= 0):
        raise ValueError("need aligned depth cells and resolved harmonic orders at positive frequency")
    return _depth(power_error, **data)


def phase_trap(*, cells, phases, order, samples, **data):
    """Apply contraction to a projected thermal map, checking projection separately."""
    import numpy as np
    box = _setup(data, cells, phases, order, samples)
    if "image" not in box:
        return dict(status=box["status"], stage="depth", depth=box)
    ratio = float(box["image"]["ratio"])
    if ratio >= 1.:
        return dict(status="unresolved_contraction", ratio=ratio)
    low, high = box["low_K"], box["high_K"]
    sensitivity = _source(data["pump"], low, high)[2]
    q = _candidate(data, order, samples, cells, low, high)
    row = _audit(data, q, low, high, sensitivity, phases)
    if not np.isfinite(list(row.values())).all():
        return dict(status="unresolved_numerical")
    radius = row["residual_K"]/(1-ratio)
    status = "unresolved_overlap"
    if row["sampled_margin_K"]+radius < -data["guard_K"]:
        status = "excluded"
    elif row["inner_margin_K"]-radius > data["guard_K"]:
        status = "unique_in_box"
    return dict(row, status=status, ratio=ratio, radius_K=radius,
                front_peak_K=[row["front_K"]-radius, row["front_K"]+radius+row["phase_error_K"]])
