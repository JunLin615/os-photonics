"""Derivative cancellation and an independent flux check."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_green_bound import green_bound


def check():
    data = example()
    pump = dict(data["pump"], n=[1.6, .08], dn_dK=0., dk_dK=0.)
    settings = dict(thermal=data["thermal"], interval_K=[300., 320.], segments=64)
    row = green_bound(**settings, pump=pump)
    assert row["relative_source_per_W"] == row["ratio"] == 0.
    index = complex(*pump["n"])
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    u = np.exp(1j*b*index)
    a = (index-1)/(index+1)
    c = (index-pump["substrate_n"])/(index+pump["substrate_n"])
    f = 2/(1+index)/(1-a*c*u*u)
    r, t = f*(1+c*u*u)-1, f*u*(1+c)
    absorption = 1-abs(r)**2-pump["substrate_n"]*abs(t)**2
    assert 0 < absorption <= b*(index**2).imag*np.mean(row["field_upper"]**2)
    live = green_bound(**settings, pump=data["pump"])
    assert .32*live["relative_source_per_W"] < .9999 < .96*live["relative_source_per_W"]
    try:
        green_bound(**dict(settings, interval_K=[300., 320.1]), pump=data["pump"])
    except ValueError:
        return
    raise AssertionError("unsupported material extrapolation")


if __name__ == "__main__":
    check()
