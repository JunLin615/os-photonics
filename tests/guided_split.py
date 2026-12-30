"""Independent scattering weights and exact parent power checks."""
import numpy as np
from os_photonics.guided_feedback import pump_jacobian
from os_photonics.guided_split import split_power


def check():
    pump = dict(reference_K=300., valid_K=[300., 320.], substrate_n=1.52, wavelength_nm=532.,
                thickness_nm=120., n=[2.1, .08], dn_dK=-.003, dk_dK=.004)
    t = np.array([[304., 308.], [.1j, .3]])
    q = np.array([[.02, .01], [.004, .003j]])
    args = dict(pump=pump, temperature_K=t, power_W=q, factor=3, phases=32)
    r = split_power(**args)
    assert r["status"] == "computed" and r["balance_max_W"] < 1e-16
    child = []
    for angle in np.arange(32)*2*np.pi/32:
        z = 2*np.exp(1j*angle)
        temp = (t[0]+z*t[1]).real
        power = (q[0]+z*q[1]).real
        coarse, _ = pump_jacobian(**pump, temperature_K=temp)
        fine, _ = pump_jacobian(**pump, temperature_K=np.repeat(temp, 3))
        np.testing.assert_allclose(coarse, fine.reshape(2, 3).sum(axis=1), atol=1e-14, rtol=0.)
        child.append(fine*np.repeat(power/coarse, 3))
    expected = np.fft.rfft(child, axis=0, norm="forward")
    np.testing.assert_allclose(r["power_W"], expected[:2], atol=1e-15, rtol=0.)
    np.testing.assert_allclose(r["dropped_max_W"], abs(expected[2:]).max(), atol=1e-15, rtol=0.)
    assert split_power(**dict(args, temperature_K=t+20j*np.array([[0, 0], [1, 0]])))["status"] == "unresolved_range"
    assert split_power(**dict(args, power_W=-q))["status"] == "negative_sample"
    with np.testing.assert_raises(ValueError):
        split_power(**dict(args, factor=0))


if __name__ == "__main__":
    check()
