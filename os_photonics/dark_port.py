"""Reject known complex field components before calibrated photon counting."""
from math import isfinite, log1p
import numpy as np
from scipy.stats import poisson
from .mode_counts import H, C


def design(*, target, reject):
    """Maximum target coupling at unit norm subject to exact complex nulls."""
    y = np.asarray(target, complex)
    a = np.asarray(reject, complex)
    if (y.ndim != 1 or a.ndim != 2 or a.shape[1] != len(y) or not a.shape[0]
            or not np.isfinite(y).all() or not np.isfinite(a).all()):
        raise ValueError("expected target vector and matching rejection rows")
    norms = np.linalg.norm(a, axis=1)
    if not np.all(norms > 0):
        raise ValueError("zero rejection vector")
    u, s, _ = np.linalg.svd((a/norms[:, None]).T, full_matrices=False)
    if len(s) != len(a) or s[-1] <= 1e-10*s[0]:
        raise ArithmeticError("unresolved rejection basis")
    r = y.copy()
    for _ in range(2):
        r -= u@(u.conj().T@r)
    gain = np.linalg.norm(r)
    if not gain > 1e-12*np.linalg.norm(y):
        raise ArithmeticError("no resolved target outside rejected space")
    return r/gain


def powers(*, field, mode, gain_error, field_error):
    """Power interval, allowing multiplicative gain then an additive field disk."""
    a = np.asarray(field, complex)
    if (a.ndim != 1 or not len(a) or not np.isfinite(a).all()
            or not all(isfinite(v) and v >= 0 for v in (gain_error, field_error))):
        raise ValueError("use finite field and nonnegative error radii")
    norm = float(np.linalg.norm(a))
    if mode is None:
        amplitude = norm
    else:
        v = np.asarray(mode, complex)
        if v.shape != a.shape or not abs(np.linalg.norm(v)-1) < 1e-12:
            raise ValueError("expected a unit receiver")
        amplitude = float(abs(np.vdot(v, a)))
    e = gain_error*amplitude+field_error*norm
    return [max(0., amplitude-e)**2, (amplitude+e)**2]


def threshold(*, first_W, second_W, wavelength_nm, efficiency, seconds, dark_s):
    """Minimax equal-prior risk for two independent scalar mean intervals."""
    if not (all(map(isfinite, (wavelength_nm, efficiency, seconds, dark_s)))
            and min(wavelength_nm, seconds) > 0 and 0 < efficiency <= 1 and dark_s >= 0):
        raise ValueError("invalid photon conversion parameters")

    def means(interval):
        lo, hi = interval
        if not 0 <= lo <= hi or not isfinite(hi):
            raise ValueError("expected ordered nonnegative powers")
        return [(p*efficiency*wavelength_nm*1e-9/(H*C)+dark_s)*seconds for p in (lo, hi)]

    a, b = means(first_W), means(second_W)
    low, high = (a, b) if a[0] <= b[0] else (b, a)
    if low[1] >= high[0]:
        return dict(means=[a, b], status="overlap", risk=.5)
    x, y = low[1], high[0]
    if not isfinite(y) or y > 2**52:
        raise ArithmeticError("unresolved integer count threshold")
    k = int((y-x)/log1p((y-x)/x)) if x else 0
    risk = .5*(poisson.sf(k, x)+poisson.cdf(k, y))
    if not isfinite(risk):
        raise ArithmeticError("nonfinite count tail")
    return dict(means=[a, b], status="separated", risk=float(risk),
                low_index=int(low is b), max_low_count=k)


def balanced(*, field, mode, gain_error, field_error, reference_W, reference_error):
    """Enclose each 50:50 output power, relaxing the common complex reference."""
    if (not isfinite(reference_W) or reference_W < 0 or not isfinite(reference_error)
            or reference_error < 0 or mode is None):
        raise ValueError("expected a coherent receiver and nonnegative reference power and error")
    powers(field=field, mode=mode, gain_error=gain_error, field_error=field_error)
    a = np.vdot(mode, field)
    r = reference_W**.5
    e = abs(a)*gain_error+np.linalg.norm(field)*field_error+r*reference_error
    return [[max(0., abs(a+s*r)-e)**2/2, (abs(a+s*r)+e)**2/2] for s in (1, -1)]


def difference_test(*, first_W, second_W, wavelength_nm, efficiency, seconds, dark_s):
    """Count difference error bound at a midpoint threshold on the worst means."""
    from scipy.stats import skellam

    if not (all(map(isfinite, (wavelength_nm, efficiency, seconds, dark_s)))
            and min(wavelength_nm, seconds, dark_s) > 0 and 0 < efficiency <= 1):
        raise ValueError("expected positive known dark rate per counter and photon parameters")

    def means(pair):
        powers_W = np.asarray(pair, float)
        if (powers_W.shape != (2, 2) or not np.isfinite(powers_W).all() or np.any(powers_W < 0)
                or np.any(powers_W[:, 0] > powers_W[:, 1])):
            raise ValueError("expected ordered plus and minus port powers")
        m = (dark_s+powers_W*efficiency*wavelength_nm*1e-9/(H*C))*seconds
        if not np.isfinite(m).all():
            raise ArithmeticError("unresolved mean")
        return m

    a, b = means(first_W), means(second_W)
    # Increasing the plus mean or decreasing the minus mean shifts
    # the whole difference law right by independent Poisson additions.
    for i, (left, right) in enumerate(((a, b), (b, a))):
        p, q = left[0, 1], left[1, 0]
        r, s = right[0, 0], right[1, 1]
        if p-q < r-s:
            k = int(np.floor(((p-q)+(r-s))/2))
            risk = .5*(skellam.sf(k, p, q)+skellam.cdf(k, r, s))
            if not 0 <= risk <= 1:
                raise ArithmeticError("unresolved count difference tail")
            return dict(status="bounded", low_index=i, max_low_difference=k,
                        worst_means=[[p, q], [r, s]], upper=float(min(.5, risk)))
    return dict(status="overlap", upper=.5)
