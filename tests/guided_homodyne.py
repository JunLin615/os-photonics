"""Complex projection phase and power normalization controls."""
import numpy as np
from os_photonics.guided_fringe import guided_homodyne


def check():
    a = dict(weights=[.5, .5], static_m=[0., 0.], modulation_m=[0., 0.])
    args = dict(arm=a, local_field=1j, sidebands=4, wavelength_nm=633.)
    for mode, plus, minus in (([1., -1.], .5, .5), ([1j, 1j], 0., 2.), ([-1j, -1j], 2., 0.)):
        result = guided_homodyne(**args, analyzer=mode)
        for port, dc in (("bright", plus), ("dark", minus)):
            np.testing.assert_allclose(result[port]["dc"], dc, atol=1e-14)
            assert not any(result[port]["peak"])
    for mode in ([.5, .5], [1.], [1., float("nan")]):
        try:
            guided_homodyne(**args, analyzer=mode)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid mode accepted")


if __name__ == "__main__":
    check()
