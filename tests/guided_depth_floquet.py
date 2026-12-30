"""Pure thermal layered mode, loss derivative and frequency symmetry."""
import numpy as np
from scipy.optimize import brentq
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_cycle import _grid
from os_photonics.guided_depth_floquet import _loss, depth_floquet, real_mode


def check():
    data = example()
    spec = {k: data[k] for k in ("pump", "thermal", "bath_K", "incident_W", "peak_W", "frequency_Hz")}
    spec.update(steps=200, tolerance_K=1e-10, phases=32, degree=12, order=8, sidebands=4)
    thermal = spec["thermal"]
    film = thermal["cap"]

    def insulated(rate):
        # Front temperature 1 K, zero flux. Thermal flux per unit area.
        def layer(properties, depth):
            k = properties["conductivity_W_mK"]
            w = np.sqrt(-rate*properties["capacity_J_m3K"]/k)
            return np.cos(w*depth), np.sin(w*depth), k*w

        c, s, z = layer(film, film["thickness_m"])
        t, f = c-film["contact_m2K_W"]*s*z, s*z
        c, s, z = layer(thermal, thermal["height_m"])
        return c*t-s*f/z

    ref = brentq(insulated, -30000., -10000.)
    cold = depth_floquet(**spec, multiplier=0.)["matrix"]
    row = real_mode(cold, -30000., -10000.)
    print("layer reference", ref, row)
    assert row["relative_residual"] <= 1e-9 and abs(row["rate_per_s"]/ref-1) <= 1e-5
    assert real_mode(cold, 0., 100.)["status"] == "unresolved_bracket"
    d = _grid(12)[0]
    t = np.linspace(302., 305., 26).reshape(2, -1)
    direction = np.cos(t)
    power = np.array([.2, .12])
    pump = spec["pump"]
    plus, minus = [_loss(pump, t+h*direction, d, power)[0] for h in (.001, -.001)]
    jac = _loss(pump, t, d, power)[1]
    np.testing.assert_allclose((plus-minus)/.002, (jac @ direction[..., None])[..., 0],
                               rtol=1e-6, atol=1e-11)
    live = depth_floquet(**spec)["matrix"]
    reverse = np.arange(117).reshape(9, 13)[::-1].ravel()
    np.testing.assert_allclose(live(3+5j)[np.ix_(reverse, reverse)], live(3-5j).conj(), atol=1e-12)
    assert depth_floquet(**dict(spec, incident_W=.6, peak_W=.36))["status"] == "unresolved_range"


if __name__ == "__main__":
    check()
