"""Uniform one-dimensional surface oscillation and rectangle controls."""
import numpy as np
from os_photonics.guided_temperature import guided_temperature


def test():
    args = dict(size_m=[.2, .3, .1], pump_m=[[0, .2], [0, .3]],
                dc_W=.7, peak_W=.5, frequency_Hz=3, conductivity_W_mK=2,
                capacity_J_m3K=100., order=8, divisions=10)
    ref = guided_temperature(**args)
    a = np.sqrt(2j*np.pi*3*100/2)
    ac = .5*np.sinh(.1*a)/(2*a*np.cosh(.1*a)*.2*.3)
    dc = .7*.1/(2*.2*.3)
    np.testing.assert_allclose(ref["front_dc_K"], dc, rtol=1e-12)
    np.testing.assert_allclose(ref["front_peak_K"], ac, rtol=1e-12)
    np.testing.assert_allclose(ref["peak_rise_K"], dc+abs(ac), rtol=1e-12)
    assert ref["tail_dc_K"] == ref["tail_peak_K"] == ref["interpolation_K"] == 0
    for bad in (dict(peak_W=1.), dict(order=True), dict(frequency_Hz=0),
                dict(pump_m=[[0, .2], [-.1, .2]])):
        try:
            guided_temperature(**dict(args, **bad))
        except ValueError:
            pass
        else:
            raise AssertionError("invalid temperature input")


if __name__ == "__main__":
    test()
