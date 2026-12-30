"""Synthetic rotating quadratures. #1110 comment 8231044087."""
import json
import numpy as np
from os_photonics.probe_counts import calibrate
from os_photonics.utilities import guide


def rows():
    rng = np.random.default_rng(61509)
    target = np.array([.3+.4j, -.2+.1j])
    sign = np.array([1., -1.])
    args = guide("probe_counts")["example"]
    for photons in (10**10, 10**14):
        for half, lag in ((0, 0), (5, 10), (250, 100), (1000, 500)):
            timing = dict(signal_half_s=half*1e-6, pilot_half_s=half*1e-6,
                          midpoint_lag_s=lag*1e-6, max_rate_rad_s=2.)
            for draw in range(32):
                rate = 2*sign*(-1)**draw

                def expose(port, offset, bias):
                    t = (offset+half*np.array([-1., -1., 1., 1.]))*1e-6
                    phase = (sign*(.001+bias))[:, None]+rate[:, None]*t
                    field = port[:, None]*np.exp(1j*phase)
                    mu = 10+photons*abs(field.conj()+[1, -1, 1j, -1j])**2/2
                    return rng.poisson(mu).tolist()

                signal = expose(target, 0, 1e-5)
                monitor = dict(counts=expose(np.ones(2), lag, 0), photons=photons,
                               differential_rad=1e-5, unit=True)
                for name, mode in [("assumed_sync", dict(synchronous=True, paired_rotation=True)),
                                   ("timing", dict(timing=timing))]:
                    request = dict(args, photons=photons, counts=signal, monitor=dict(monitor, **mode),
                                   source="synthetic clock slope", alpha=.005, phase_error_rad=0, wavelength_nm=532,
                                   band_deg=[60, 120])
                    answer = calibrate(**request)
                    status = answer["status"]
                    if status == "outer_bound":
                        ok = all(abs(complex(*p["center"])-v) <= p["radius"]
                                 for p, v in zip(answer["probes"], target))
                        status = "covered" if ok else "miss"
                    yield dict(half_us=half, lag_us=lag, draw=draw, mode=name, status=status,
                               request=request, result=answer)


if __name__ == "__main__":
    for row in rows():
        print(json.dumps(row, allow_nan=False))
