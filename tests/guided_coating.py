"""Moving reference and independent two-layer optical derivative controls."""
import numpy as np
from os_photonics import solve
from os_photonics.guided_coating import guided_coating


def check():
    args = dict(wavelength_nm=633., substrate_n=1.52, reference_K=300., valid_K=[290., 310.],
                weights=[1.], temperature_K=[302.], temperature_peak_K=[1.+2j],
                opd_m=[3e-9], opd_peak_m=[1e-10+2e-10j])
    vacuum = dict(n=1., thickness_nm=88., dn_dK=0., expansion_per_K=.02)
    empty = guided_coating(**args, layers=[])
    spacer = guided_coating(**args, layers=[vacuum])
    k = 2*np.pi/633e-9
    phase = np.exp(2j*k*88e-9)
    for sign in ("positive", "negative"):
        assert abs(spacer[sign]["coating"]) < 1e-14
        assert abs(spacer[sign]["total"]-phase*empty[sign]["total"]) < 1e-14

    layers = [dict(n=1.88, thickness_nm=120., dn_dK=.002, expansion_per_K=.0004),
              dict(n=1.3, thickness_nm=213., dn_dK=-.001, expansion_per_K=.0007)]
    r = guided_coating(**args, layers=layers)
    def query(t):
        return dict(task="film", wavelength_nm=633., substrate_n=1.52, angle_deg=0., polarization="s",
                    layers=[dict(n=m["n"]+m["dn_dK"]*t,
                                 thickness_nm=m["thickness_nm"]*(1+m["expansion_per_K"]*t))
                            for m in layers])
    step = .001
    temps = [2.-step, 2., 2.+step]
    expansion = sum(m["expansion_per_K"]*m["thickness_nm"]*1e-9 for m in layers)
    optical = [complex(*row["result"]["r"])*np.exp(1j*k*(3e-9-2*expansion*t))
               for row, t in zip(solve([query(t) for t in temps]), temps)]
    assert abs(r["carrier"]-optical[1]) < 1e-12
    for sign, temp in (("positive", 1+2j), ("negative", 1-2j)):
        slope = (optical[2]-optical[0])/(2*step)
        assert abs(r[sign]["coating"]-.5*temp*slope) < 1e-10
    try:
        guided_coating(**dict(args, temperature_peak_K=[9j]), layers=layers)
    except ValueError:
        pass
    else:
        raise AssertionError("temperature excursion accepted")


if __name__ == "__main__":
    check()
