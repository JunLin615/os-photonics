"""Analytic nulls, projection loss and harmonic phase conventions."""
from math import pi
import numpy as np
from scipy.special import jv
from os_photonics.guided_fringe import guided_fringe


def check():
    zero = dict(weights=[1], static_m=[0], modulation_m=[0])
    args = dict(arm_a=zero, arm_b=zero, wavelength_nm=1000., bias_turns=0.,
                sidebands=10, harmonics=3)
    result = guided_fringe(**args)
    assert result["bright"]["dc"] == 1 and result["dark"]["dc"] == 0
    split = dict(weights=[.5, .5], static_m=[0., .5e-6], modulation_m=[0., 0.])
    out = guided_fringe(**dict(args, arm_a=split))
    np.testing.assert_allclose([out[k]["dc"] for k in ("bright", "dark", "rejected")],
                               [.25, .25, .5], atol=1e-14)
    phase = np.exp(.63j)
    ac = dict(zero, modulation_m=[phase*1e-6/(2*pi)])
    for n in (2, 5, 10):
        out = guided_fringe(**dict(args, arm_b=ac, sidebands=n, bias_turns=.25))
        analytic = [jv(1, 1.)*phase, 0, -jv(3, 1.)*phase**3]
        assert max(abs(out["dark"]["peak"]-np.asarray(analytic))) <= out["port_tail"]["peak"]+1e-14
    for bad in (dict(zero, weights=[-1]), dict(zero, static_m=[1j]),
                dict(zero, modulation_m=[.01]), dict(zero, weights=[.99])):
        try:
            guided_fringe(**dict(args, arm_a=bad))
        except ValueError:
            pass
        else:
            raise AssertionError("unresolved arm accepted")


if __name__ == "__main__":
    check()
