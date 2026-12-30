"""Common clock scaling of pulse histories, detector delays and gate widths."""
import numpy as np
from .thermal_receiver import _intervals
from .cooling_receiver import _basis


def prepare(*, points_m, power_W, receivers_m, length_m, capacity_J_m3K, conductivity_W_mK, order):
    """Group the mixed cube modes by equal decay rate for repeated protocols."""
    p, w = np.asarray(points_m, float), np.asarray(power_W, float)
    if (not all(0 < v < np.inf for v in (length_m, capacity_J_m3K, conductivity_W_mK))
            or type(order) is not int or order <= 0 or w.ndim != 1 or not len(w)
            or np.any(w < 0) or not np.isfinite(w.sum()) or p.shape != (len(w), 3)
            or not np.all((p >= 0) & (p <= length_m))):
        raise ValueError("invalid cube, order, position or power")
    receivers = _intervals(receivers_m, length_m)
    n = np.arange(order)
    wave = np.pi*np.array([n, n, n+.5])
    moments = np.zeros((order, order**2))
    for start in range(0, len(w), 512):
        block = slice(start, start+512)
        x, y, z = (p[block]/length_m).T[..., None]*wave[:, None, :]
        yz = np.cos(y)[:, :, None]*np.sin(z)[:, None, :]
        moments += (np.cos(x)*w[block, None]).T@yz.reshape(len(x), -1)
    # k(k+1)+1/4 is the depth contribution in units of pi².
    labels = n[:, None, None]**2+n[None, :, None]**2+n*(n+1)
    weights = np.where(n, 2., 1.)
    moments = moments.reshape(labels.shape)*2*weights[:, None, None]*weights[None, :, None]
    q = np.pi**2*(np.arange(labels.max()+1)+.25)
    scale = length_m*conductivity_W_mK
    if not 0 < scale < np.inf or (w.sum() > 0 and not 0 < w.sum()/scale < np.inf):
        raise ArithmeticError("unresolved thermal scale")
    rows = []
    for x, y, z in zip(*_basis(receivers, n)):
        data = moments*x[:, None, None]*y[None, :, None]*z
        rows.append(np.bincount(labels.ravel(), weights=data.ravel())/(scale*q))
    rates = q*(conductivity_W_mK/capacity_J_m3K)/length_m**2
    if not np.isfinite(rows).all() or not np.all((rates > 0) & (rates < np.inf)):
        raise ArithmeticError("unresolved mode scale")
    return dict(rates=rates, rows=np.array(rows), order=order, source_scale=w.sum()/scale)


def envelope(*, prepared, history, gates, offsets_s, radius):
    """Return fifth-degree numerator coefficients and uniform remainders in K."""
    rates, rows = prepared["rates"], prepared["rows"]
    pulses, windows, delays = map(lambda x: np.asarray(x, float), (history, gates, offsets_s))
    if (not 0 <= radius < 1 or delays.shape != (len(rows),)
            or pulses.ndim != 2 or not len(pulses) or pulses.shape[1] != 3
            or windows.ndim != 2 or not len(windows) or windows.shape[1] != 2
            or not all(np.all((x >= 0) & (x < np.inf)) for x in (pulses, windows, delays))
            or np.any(pulses[:, 1] <= pulses[:, 0]) or np.any(windows[:, 0] <= 0)):
        raise ValueError("invalid radius, history, gates or offsets")
    coeff = np.zeros((len(windows), len(rows), 6))
    error = np.zeros(coeff.shape[:2])
    m = prepared["order"]
    gain = pulses[:, 2].sum()*prepared["source_scale"]
    for i, (start, width) in enumerate(windows):
        for j, delay in enumerate(delays):
            amp = rows[j]/(rates*width) if width else rows[j]
            z = (start+delay)*(1-radius)*4*rates[0]
            error[i, j] = (56/np.pi**2)*np.exp(max(-700., -z*m*m))/(-np.expm1(-z*(2*m+1)))*gain
            if gain > 0 and error[i, j] <= 0:
                raise ArithmeticError("unresolved tail")
            for a, b, g in pulses:
                for age, sign in ((a, g), (b, -g)):
                    for offset, scale in ([(0., sign), (width, -sign)] if width else [(0., sign)]):
                        u = rates*(start+delay+age+offset)
                        term = amp*scale*np.exp(-u)
                        for k in range(6):
                            coeff[i, j, k] += term.sum()
                            term *= -u/(k+1)
                        # Bound the sixth derivative at the earliest scale.
                        rem = abs(amp*scale)*np.exp(-u*(1-radius))*(radius*u)**6/720
                        error[i, j] += rem.sum()/(1-radius if width else 1.)
    if not np.isfinite(coeff).all() or not np.isfinite(error).all():
        raise ArithmeticError("unresolved clock expansion")
    return dict(coeff=coeff, error_K=error, divided=windows[:, 1] > 0, radius=radius)


def deviation(model, reference=None):
    """Bound deviation from center or difference under the SAME fractional clock."""
    c, r = model["coeff"].copy(), model["radius"]
    err = model["error_K"].copy()
    if reference is None:
        # Compare to the truncated center value, not another uncertain clock.
        c[model["divided"], :, 1] -= c[model["divided"], :, 0]
        c[..., 0] = 0
    else:
        if (r != reference["radius"] or c.shape != reference["coeff"].shape
                or not np.array_equal(model["divided"], reference["divided"])):
            raise ValueError("incompatible clock expansions")
        c -= reference["coeff"]
        err += reference["error_K"]
    bound = abs(c)@(r**np.arange(6))
    bound[model["divided"]] /= 1-r
    return bound+err
