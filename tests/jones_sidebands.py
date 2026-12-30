"""Disjoint signed sideband sums for threefold rotation or higher."""
import numpy as np
from os_photonics.cylindrical_recoil import winding_increment

args = dict(difference_moments=[dict(center_nm=[112, 1, 48],
                                     moment_nm3=[[300, 10], [15, 80], [-20, 40]])],
            direction=np.array([1, 2, 5])/np.sqrt(30), nodes=16, cutoff=14, irradiance_W_m2=1000,
            wavelength_nm=488)
for j in (3, 4, 5):
    for first in (True, False):
        a, b, pair = [winding_increment(**args, winding=k, paired=flag, first_only=first)
                      for k, flag in ((j, False), (-j, False), (j, True))]
        for key in ("axial_N", "torque_Nm", "net_W", "other_W", "power_W"):
            np.testing.assert_allclose(pair[key], np.array(a[key])+b[key], rtol=1e-12)
        assert pair["other_W"] > 0 and pair["net_W"] == -pair["other_W"]
