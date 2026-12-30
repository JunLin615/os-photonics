"""Check continuous-depth roots against the insulated-to-bath rod."""
import numpy as np
from scipy.optimize import brentq
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_modes import depth_modes


def check():
    data = example()
    thermal = data["thermal"]
    cap = dict(thermal["cap"], conductivity_W_mK=100., capacity_J_m3K=1e6, contact_m2K_W=0.)
    rod = dict(thermal, cap=cap, height_m=cap["thickness_m"])
    spec = dict(thermal=rod, pump=data["pump"], incident_W=.04, bath_K=300.,
                steps=256, nodes=33, tolerance=1e-9, max_nodes=2049)
    result = depth_modes(**spec, multiplier=0.)
    assert result["status"] == "computed"
    fun = result["determinant"]
    scale = 100./(1e6*(2*rod["height_m"])**2)
    # With frozen feedback the optical block does not depend on rate.
    # The determinant divided by its zero-rate value is exactly cosh.
    z = np.array([0., -1., -4., 2j, -3j, 1+1j])
    np.testing.assert_allclose(fun(scale*z)/fun(0.), np.cosh(np.sqrt(z)), rtol=1e-10)
    for j in range(4):
        lo, hi = -(np.pi*(j+1))**2, -(np.pi*j)**2
        root = brentq(lambda v: float(fun(scale*v).real), lo, hi)
        np.testing.assert_allclose(root, -(np.pi*(j+.5))**2, rtol=1e-8)

    real = dict(spec, thermal=thermal, incident_W=.2, steps=64)
    for mult, interval in ((1., (-3e4, -1e4)), (40., (1e6, 2e6))):
        f = depth_modes(**real, multiplier=mult)["determinant"]
        assert np.prod(f(interval).real) < 0
        np.testing.assert_allclose(f(2+3j), f(2-3j).conj(), rtol=1e-12)
    assert depth_modes(**dict(real, incident_W=.8))["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
