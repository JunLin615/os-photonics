"""Thermal moment bounds above one inverse diffusion length per layer."""
import numpy as np
from os_photonics.guided_cap import cap_response
from os_photonics.guided_moment_transfer import moment_response
from guided_smooth import setup


def study():
    modes = [10240, 16384, 24576, 32768]
    lateral = (np.pi*np.array(modes)/1e-4)**2
    spec = setup(.5, 16, 3)
    thermal = spec["thermal"]
    cap = thermal["cap"]
    # Ten mW equivalent in the last layer, near the contact or uniform.
    share = np.eye(8)[-1]
    for hz in (0., 12*spec["frequency_Hz"]):
        w = 2*np.pi*hz
        a = 1e-4*np.sqrt(lateral+1j*w*1e6/100.)
        for sheet in (False, True):
            y = .499
            arg = dict(source_depth_m=cap["thickness_m"]*(7.5+y)/8) if sheet else dict(source_fractions=share.tolist())
            ref = cap_response(**cap, support_argument=a, support_resistance=1e-6, omega=w,
                               lateral_per_m2=lateral, slices=8, **arg)
            temp = .01*np.array(list(ref["slices_m2K_W"])).T/1e-8
            flux = .01*ref["flux_ratio"]
            for degree in (8, 16, 24):
                j = np.arange(degree+1)
                shape = y**j if sheet else (j%2 == 0)*(.5**j)/(j+1)
                power = .01*np.tile(share[:, None]*shape, (len(modes), 1, 1))
                row = moment_response(thermal=thermal, length_m=1e-4, modes=modes, frequency_Hz=hz,
                                      moments_W=power, variation_W=power[:, :, 0])
                dt = abs(row["temperature_K"]-temp)
                df = abs(row["support_W"]-flux)
                bt, bf = row["temperature_tail_K"], row["support_tail_W"]
                assert np.all(dt <= bt+1e-12) and np.all(df <= bf+1e-15)
                print(hz, "sheet" if sheet else "uniform", degree, "max errors", dt.max(), df.max(),
                      "max bounds", bt.max(), bf.max(), "passes", (bt.max(axis=1) <= 1e-5).sum(),
                      (bf <= 1e-9).sum())


if __name__ == "__main__":
    study()
