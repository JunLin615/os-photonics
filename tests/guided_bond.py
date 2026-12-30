"""Elastic film transfer and homogeneous continuation on a guided substrate."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_bond import bond
from os_photonics.guided_patch import guided_patch
from os_photonics.guided_coating import guided_coating


def transfer():
    for w in (0., 1., 7.):
        for k2 in (0., .3, 5.):
            support = .3-.02j*w
            thermal = .05-.01j*w
            pressure = .72
            a, b, cells = bond(lateral=k2, omega=w, support_m_Pa=support,
                               thickness_m=.4, E_Pa=5., nu=.25, density_kg_m3=2., mass_per_s=.3)
            base = a*thermal+b*pressure*support
            changes = list(cells(base, pressure, 5))
            # [inward displacement, compression] propagated outward.
            step = expm(.08*np.array([[0., 1/6.], [2*k2+2*(-w*w+.3j*w), 0.]]))
            total = np.linalg.matrix_power(step, 5)
            q = (pressure-total[1, 0]*thermal)/(total[1, 1]+total[1, 0]*support)
            state = np.array([thermal+support*q, q])
            np.testing.assert_allclose(base, state[0], rtol=1e-12)
            for change in reversed(changes):
                last = state
                state = step @ last
                np.testing.assert_allclose(change, last[0]-state[0], atol=1e-14)


def continuation():
    mechanical = dict(E_Pa=3., nu=.21, density_kg_m3=2., mass_per_s=.3)
    cap = dict(slices=5, thickness_m=.2, conductivity_W_mK=1., capacity_J_m3K=1., contact_m2K_W=0.)
    for hz in (0., .2, 1.1):
        data = dict(pump_m=[[0., .7], [0., .4]], probe_m=[[.1, .6], [.2, .8]],
                    heat_W=0., force_N=1., conductivity_W_mK=1., capacity_J_m3K=1.,
                    alpha_per_K=0., frequency_Hz=hz, orders=[10, 8], **mechanical)
        one = guided_patch(**data, size_m=[1., 1., 1.2])
        two = guided_patch(**data, size_m=[1., 1., 1.], thermal_cap=cap, mechanical_cap=mechanical)
        np.testing.assert_allclose(two["force"]-2*sum(two["extensions_m"]), one["force"], rtol=1e-12)


def air():
    # Index matched to vacuum, moving entrance phase cancels thickness modulation.
    layer = dict(n=1., thickness_nm=101., dn_dK=0., expansion_per_K=0.)
    r = guided_coating(wavelength_nm=633., substrate_n=1.52, layers=[layer], reference_K=300.,
                       valid_K=[290., 310.], weights=[1.], temperature_K=[300.], temperature_peak_K=[0.],
                       opd_m=[0.], opd_peak_m=[0.], extension_m=[[1e-9]], extension_peak_m=[[1e-9+2e-9j]])
    for s in ("positive", "negative"):
        assert abs(r[s]["total"]) < 1e-16


if __name__ == "__main__":
    transfer()
    continuation()
    air()
