"""Polynomial Green moments from independent monomial antiderivatives."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_distributed import _moments


def check():
    thermal = example()["thermal"]
    film = thermal["cap"]
    area = thermal["area_m2"]
    b = (thermal["height_m"]/thermal["conductivity_W_mK"]+film["contact_m2K_W"])/area
    r = film["thickness_m"]/(area*film["conductivity_W_mK"])
    for degree in (12, 20):
        n = degree+1
        z = (1-np.cos(np.pi*np.arange(n)/degree))/2
        gram, _, weights = _moments(thermal, z)
        assert np.linalg.eigvalsh(gram).min() > 0.
        powers = np.arange(n)
        monomial = z[:, None]**powers
        np.testing.assert_allclose(weights @ monomial, 1/(powers+1), rtol=1e-10)
        cross = b/(powers+1)+r*(1-z[:, None]**(powers+2))/((powers+1)*(powers+2))
        np.testing.assert_allclose(gram[:n, n:] @ monomial, cross, rtol=1e-9, atol=1e-10)
        pair = (b+r/(powers[:, None]+powers+3))/np.outer(powers+1, powers+1)
        np.testing.assert_allclose(monomial.T @ gram[n:, n:] @ monomial, pair, rtol=1e-9, atol=1e-10)


if __name__ == "__main__":
    check()
