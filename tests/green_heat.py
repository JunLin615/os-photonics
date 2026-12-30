"""Volume, uniform sphere, origin frame and lossless limit."""
import numpy as np
from os_photonics.green_heat import sample
from os_photonics.shell_heat import point_heat
from os_photonics.vector_shell import solve

base = dict(wavelength_nm=532, radius_nm=142.08, core=1.5+.01j, spin=-1, counter=1j,
            order=8, radial=14, polar=16, azimuth=33, irradiance_W_m2=1000)
args = dict(harmonics={0: lambda r, u: 0*r+0*u}, degrees=3)
green = sample(**base, **args)
ref = solve(**base, shell_index=lambda p: np.full(p.shape[:2], base["core"]), samples=True)
np.testing.assert_allclose(green["samples"]["electric"], ref["samples"]["electric"],
                           rtol=1e-8, atol=1e-9)
np.testing.assert_allclose(green["samples"]["weights_nm3"].sum(),
                           4*np.pi*base["radius_nm"]**3/3, rtol=1e-12)
src = point_heat(green, source="synthetic", axes_bench=np.eye(3)[[2, 0, 1]])
np.testing.assert_allclose(src["total_W"], ref["heat_W"], rtol=1e-10)
assert abs(src["centroid_m"][1]) > 1e-9
lossless = sample(**dict(base, core=1.5), **args)
assert lossless["heat_W"] == 0
assert point_heat(lossless, source="lossless")["centroid_m"] is None
