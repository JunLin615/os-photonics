"""Point source near a layer face against the independent sheet Green function."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_cap import cap_response
from os_photonics.guided_moment_transfer import moment_response


def check():
    thermal = dict(example()["thermal"], count=4)
    modes = [0, 13, 1024, 2048, 12288]
    lateral = (np.pi*np.array(modes)/1e-4)**2
    y = -.49
    cap = thermal["cap"]
    for f in (0., 1e5):
        w = 2*np.pi*f
        a = 1e-4*np.sqrt(lateral+1j*w*1e6/100.)
        ref = cap_response(**cap, support_argument=a, support_resistance=1e-6,
                           lateral_per_m2=lateral, omega=w, slices=4,
                           source_depth_m=cap["thickness_m"]*(2.5+y)/4)
        factor = 1. if f == 0. else .6+.8j
        temp = np.array(list(ref["slices_m2K_W"])).T*factor/1e-8
        flux = ref["flux_ratio"]*factor
        for degree in (0, 1, 2, 4, 8):
            power = np.zeros((len(modes), 4, degree+1), complex)
            power[:, 2] = factor*y**np.arange(degree+1)
            settings = dict(thermal=thermal, length_m=1e-4, frequency_Hz=f, modes=modes, moments_W=power)
            row = moment_response(**settings, variation_W=abs(power[:, :, 0]))
            assert np.all(abs(row["temperature_K"]-temp) <= row["temperature_tail_K"]+2e-11)
            assert np.all(abs(row["support_W"]-flux) <= row["support_tail_W"]+2e-14)
        with np.testing.assert_raises(ValueError):
            moment_response(**settings, variation_W=np.zeros((len(modes), 4)))


if __name__ == "__main__":
    check()
