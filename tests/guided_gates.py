"""Clock exclusion and finite-exposure controls."""
import numpy as np
from os_photonics.guided_gates import gate_means, clock_regions


def test():
    signal = dict(sidebands=1, dark=dict(dc=.5, peak=[.3j, .1]), port_tail=dict(dc=0.))
    gates = [[0., .5], [.5, 1.], [0., 1.]]
    values = gate_means(fringe=signal, windows=gates, port="dark")["fraction"]
    np.testing.assert_allclose(values, [.5-.6/np.pi, .5+.6/np.pi, .5], atol=1e-14)
    def regions(intervals):
        channel = dict(windows=gates, leakage=[0., 0.], absolute_error=1e-14, intervals=intervals)
        return clock_regions(fringe=signal, channels=dict(dark=channel),
                             offset_cycles=[-.5, .5], subdivisions=100)
    assert not regions([[.5, .8], [.6, .8], [.5, .5]])
    for offset in (-.5, -.071, 0., .18, .5):
        y = gate_means(fringe=signal, windows=gates, port="dark", offset=offset)["fraction"]
        assert any(lo <= offset <= hi for lo, hi in regions([[v, v] for v in y]))
    try:
        gate_means(fringe=dict(signal, sidebands=2), windows=gates, port="dark")
    except ValueError:
        pass
    else:
        raise AssertionError("missing coefficients accepted")


if __name__ == "__main__":
    test()
