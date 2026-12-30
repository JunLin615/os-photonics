"""Independent interface fluxes for nominal and perturbed absorption profiles."""
import numpy as np
from os_photonics.guided_absorption_shape import absorption_shape
from os_photonics.guided_periodic import _stack
from os_photonics.guided_cycle import example


def check():
    pump = example()["pump"]
    count, n = 8, 1024
    y = (np.arange(n)+.5)/n
    t = np.linspace(301., 308., count)
    row = absorption_shape(pump=pump, temperature_K=t, radius_K=.005, depths=y)
    assert row["status"] == "computed"
    for delta in (np.zeros(count), np.full(count, .005), .005*(-1.)**np.arange(count)):
        index = complex(*pump["n"])+complex(pump["dn_dK"], pump["dk_dK"])*(t+delta-pump["reference_K"])
        phase = 2*np.pi*pump["thickness_nm"]/(count*n*pump["wavelength_nm"])
        _, q = _stack(np.repeat(index, n)[None, :], pump["substrate_n"], phase)
        q = q.reshape(count, n)
        if not delta.any():
            np.testing.assert_allclose(q.sum(axis=1), row["fractions"], atol=1e-12, rtol=0.)
            np.testing.assert_allclose(q @ (y-.5)/row["fractions"], row["moments"][:, 1], atol=2e-8, rtol=0.)
        samples = q/q.mean(axis=1)[:, None]
        assert np.all(abs(samples-row["density"]) < row["error"]+1e-7)
    with np.testing.assert_raises(ValueError):
        absorption_shape(pump=pump, temperature_K=t, radius_K=.01, depths=[-1.])


if __name__ == "__main__":
    check()
