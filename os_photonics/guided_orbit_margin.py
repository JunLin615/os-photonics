"""Periodic generator estimates including base-orbit uncertainty."""
from .guided_contraction import _segment_bounds
from .guided_galerkin import _trial_space
from .guided_orbit_box import fixed_point


def orbit_margin(*, settings, inclusion, film_degree, support_degree, subdivisions):
    """Test fixed-point inclusion before perturbing the enclosed base."""
    import numpy as np
    if not subdivisions or not all(type(n) is int and n > 0 for n in subdivisions):
        raise ValueError("need positive phase subdivisions")
    orbit = fixed_point(**settings, **inclusion)
    if orbit["status"] != "unique_discrete" or not orbit["in_range"]:
        return dict(status="unavailable", stage="base", orbit=orbit)
    rise = np.fft.rfft(orbit["center_K"]-settings["bath_K"], axis=0, norm="forward")
    data = dict(rise_fourier_K=rise[:settings["order"]+1],
                temperature_interval_K=orbit["temperature_interval_K"])
    trial = _trial_space(data, film_degree, support_degree, 1., settings)
    reports = []
    for n in subdivisions:
        mid = (np.arange(n)+.5)/n
        row = _segment_bounds(trial, mid, n, settings, error_K=orbit["polynomial_error_K"])
        report = dict(segments=n, status=row["status"])
        if row["status"] == "computed":
            upper = row["upper_per_s"]
            report.update(upper_per_s=upper, maximum_per_s=float(upper.max()),
                          average_per_s=float(upper.mean()))
        reports.append(report)
    return dict(status="evaluated", orbit=orbit, reports=reports)
