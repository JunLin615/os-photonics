"""Replace support temperature and OPD together in the nonlinear loop."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_periodic import periodic
from os_photonics.guided_replay import replay, motion_bands
from guided_periodic_bridge import F0, support


def study(ratio):
    data = example()
    shared = dict(thermal=dict(data["thermal"], count=8), frequency_Hz=ratio*F0,
                  bath_K=data["bath_K"], coating=data["coating"], **data["mechanics"])
    spec = dict(**shared, pump=data["pump"], incident_W=data["incident_W"],
                peak_W=data["peak_W"], **data["solve"])
    p = periodic(**spec)
    r = replay(**shared, power_W=p["power_W"], subdivisions=4, phases=64)
    frequencies = [i*spec["frequency_Hz"] for i in range(len(r["support_W"]))]
    a = 1e-4*np.sqrt(2j*np.pi*np.array(frequencies[1:])*1e4)
    exact = np.r_[100., 100.*np.tanh(a)/a]
    orders = [1, -1, 2, -2]

    def bands(reflection, opd):
        v = motion_bands(reflection=reflection, opd_m=opd, wavelength_nm=633., orders=orders)
        return np.array([v["change"], v["total"]])

    ref = bands(r["reflection"], r["opd_m"])
    for n in (8, 16, 32):
        port = support(n, frequencies, True)
        difference = port["impedance_K_W"]-exact
        print(ratio, n, "impedance error", difference, abs(difference[:3]) <= .05*abs(exact[:3])+1e-10)
        updated = periodic(**spec, support_port=port)
        if updated["status"] != "computed":
            print(updated["status"])
            continue
        # Recompute the stationary-support complex field for this temperature.
        fixed = periodic(**spec, support_port=dict(port, opd_m_W=np.zeros(len(frequencies))))
        def field(row):
            return np.array([row["positive"][:2], row["negative"][:2]]).T.ravel()
        full = np.array([field(updated)-field(fixed), field(updated)])
        partial = bands(r["reflection"], port["opd_m_W"]*r["support_W"])
        for name, x, y in (("coupled", full, ref), ("motion only", partial, ref),
                           ("omitting temperature", partial, full)):
            print(name, x-y, abs(x-y) <= .01*abs(y)+1e-11)


if __name__ == "__main__":
    for ratio in (.5, 1.75):
        study(ratio)
