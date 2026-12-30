"""Analytic roots, edge zero, phase aliasing and layer replicas."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_floquet import depth_floquet
from os_photonics.guided_mode_count import count_modes


def check():
    args = dict(real_range=(-1., 1.), imaginary_range=(-1., 1.), phase_limit=float(np.pi/2))
    pair = lambda s: np.diag([s-.5j, s+.5j])
    row = count_modes(pair, **args, segments=16)
    assert row["status"] == "sampled" and row["fine"]["winding"] == 2
    assert count_modes(pair, **args, segments=1)["status"] == "unresolved_sampling"
    assert count_modes(lambda s: [[s+1]], **args, segments=8)["status"] == "unresolved_boundary"
    data = example()
    spec = {k: data[k] for k in ("pump", "thermal", "bath_K", "incident_W", "peak_W")}
    hz = 8000.
    # The pure layered roots start at -24589/s, the second is below
    # -50000/s. The first repeats at integer shifts along the imaginary axis.
    cold = depth_floquet(**spec, multiplier=0., frequency_Hz=hz, steps=200, tolerance_K=1e-10,
                         phases=32, degree=12, order=8, sidebands=3)["matrix"]
    for expected in (1, 3):
        span = float(expected*np.pi*hz)
        row = count_modes(cold, real_range=(-50000., 50000.), imaginary_range=(-span, span),
                          segments=16, phase_limit=float(np.pi/2))
        print(expected, row)
        assert row["status"] == "sampled" and row["fine"]["winding"] == expected


if __name__ == "__main__":
    check()
