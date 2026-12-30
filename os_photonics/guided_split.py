"""Subcell absorption at fixed parent temperature and Fourier power."""
from .guided_feedback import pump_jacobian
from .guided_periodic import _stack


def split_power(*, pump, temperature_K, power_W, factor, phases):
    """Split each equal parent into equal children at the parent index.

    temperature_K holds absolute cell-mean Fourier coefficients including
    DC. power_W is the corresponding series of absorbed watts. Real series
    use positive exp(+i m Omega t) coefficients without doubling.
    The returned series keeps the same orders. Recheck positivity and
    thermal validity when applying this prescribed power to a new model.
    """
    import numpy as np

    t, q = np.asarray(temperature_K), np.asarray(power_W)
    if (type(factor) is not int or factor < 1 or type(phases) is not int or phases < 1
            or t.ndim != 2 or not t.size or q.shape != t.shape or phases <= 2*(len(t)-1)
            or any(a.dtype.kind not in "fiuc" or not np.isfinite(a).all() or np.any(a[0].imag)
                   for a in (t, q))):
        raise ValueError("match real-series coefficients, subdivisions and sampling")
    count = t.shape[1]
    pump_jacobian(**pump, temperature_K=t[0].real)
    delta = 2*abs(t[1:].astype(complex)).sum(axis=0)
    lo, hi = pump["valid_K"]
    if (t[0].real-delta).min() < lo or (t[0].real+delta).max() > hi:
        return dict(status="unresolved_range")
    temperature = np.fft.irfft(t, n=phases, axis=0, norm="forward")
    power = np.fft.irfft(q, n=phases, axis=0, norm="forward")
    if power.min() < 0:
        return dict(status="negative_sample")
    slope = complex(pump["dn_dK"], pump["dk_dK"])
    index = complex(*pump["n"])+slope*(temperature-pump["reference_K"])
    phase = 2*np.pi*pump["thickness_nm"]/(count*pump["wavelength_nm"])
    _, loss = _stack(np.repeat(index, factor, axis=1), pump["substrate_n"], phase/factor)
    if loss.min() <= 0:
        return dict(status="unresolved_loss")
    loss = loss.reshape(phases, count, factor)
    weights = loss/loss.sum(axis=2, keepdims=True)
    child = (weights*power[:, :, None]).reshape(phases, count*factor)
    full = np.fft.rfft(child, axis=0, norm="forward")
    kept = full[:len(q)]
    defect = abs(kept.reshape(len(q), count, factor).sum(axis=2)-q)
    if not np.isfinite(full).all() or not np.isfinite(defect).all():
        raise ValueError("nonfinite cell powers")
    return dict(status="computed", power_W=kept, balance_max_W=float(defect.max()),
                dropped_max_W=float(abs(full[len(q):]).max(initial=0.)))
