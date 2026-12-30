"""Conditional dissipation checks and independent single-layer Fresnel fields."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_green_bound import green_bound


def check(pump, thermal, row, temp):
    b = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    rear = pump["substrate_n"]
    x = (np.arange(2048)+.5)/2048

    def field(t):
        index = complex(*pump["n"])+complex(pump["dn_dK"], pump["dk_dK"])*(t-pump["reference_K"])
        a = (index-1)/(index+1)
        c = (index-rear)/(index+rear)
        u = np.exp(1j*b*index)
        f = 2/(1+index)/(1-a*c*u*u)
        r = f*(1+c*u*u)-1
        trans = f*u*(1+c)
        return f*(u**x+c*u**(2-x)), 1-abs(r)**2-rear*abs(trans)**2

    e, _ = field(temp)
    step = 1e-5
    derivative = (field(temp+step)[1]-field(temp-step)[1])/(2*step)
    resistance = (thermal["height_m"]/thermal["conductivity_W_mK"]
                  +thermal["cap"]["contact_m2K_W"])/thermal["area_m2"]
    ratio = max(abs(e)/np.repeat(row["field_upper"], 2048//len(row["field_upper"])))
    actual = resistance*abs(derivative)
    print("K field ratio direct check", temp, ratio, actual,
          ratio <= 1.000001 and actual <= 1.000001*row["relative_source_per_W"])


if __name__ == "__main__":
    data = example()
    for interval in ([300., 320.], [303., 305.], [316., 320.]):
        for segments in (16, 64):
            row = green_bound(pump=data["pump"], thermal=data["thermal"], interval_K=interval,
                              segments=segments)
            print(interval, segments, row["status"])
            if row["status"] != "computed":
                continue
            beta = row["relative_source_per_W"]
            print("Neumann direct indirect total", row["ratio"], row["direct_per_W"],
                  row["indirect_per_W"], beta)
            for t in (interval[0]+.0001, sum(interval)/2, interval[1]-.0001):
                check(data["pump"], data["thermal"], row, t)
            for power, fraction in [(.2, .6)]+[(.6, f) for f in (.2, .3, .4, .45, .5, .6)]:
                peak = power*(1+fraction)*beta
                print(power, fraction, "peak", peak, peak < .9999, "constant mean load", power*beta, power*beta < .9999)
