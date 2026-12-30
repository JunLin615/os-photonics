"""Peak-load supersolutions and independent uniform-film checks."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_invariance import invariant


def uniform(pump, thermal, ceiling, power):
    # 256-point Gauss integration of the independent single-film formula.
    x, w = np.polynomial.legendre.leggauss(256)
    x = .5*(1+x)
    cap = thermal["cap"]
    resistance = ((1-x)*cap["thickness_m"]/cap["conductivity_W_mK"]
                  +cap["contact_m2K_W"]+thermal["height_m"]/thermal["conductivity_W_mK"])/thermal["area_m2"]
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    rear = pump["substrate_n"]
    temperatures = []
    for t in (300., .5*(300.+ceiling), ceiling):
        n = complex(*pump["n"])+complex(pump["dn_dK"], pump["dk_dK"])*(t-pump["reference_K"])
        r = (n-rear)/(n+rear)
        u = np.exp(1j*b*n*x)
        a = r*np.exp(2j*b*n)
        e = 2*(u+a/u)/(1+n-(n-1)*a)
        temperatures.append(300.+.5*power*b*(n*n).imag*(w @ (resistance*abs(e)**2)))
    return max(temperatures)


if __name__ == "__main__":
    data = example()
    for ceiling in (305., 310., 315., 320.):
        loads = [(.2, .6)]+[(.6, f) for f in (.2, .3, .4, .45, .5, .6)]
        loads += [(p, 0.) for p in (.04, .12, .2, .6, .66, .68, .8)]
        for mean, fraction in loads:
            limit = mean*(1+fraction)
            ref = uniform(data["pump"], data["thermal"], ceiling, limit)
            for n in (16, 64):
                row = invariant(pump=data["pump"], thermal=data["thermal"], bath_K=300.,
                                ceiling_K=ceiling, power_limit_W=limit, segments=n, guard_K=1e-6)
                top = row["film_K"][0]
                print(ceiling, mean, fraction, n, row["status"], top, row["relative_source"], ref, ref <= top)
