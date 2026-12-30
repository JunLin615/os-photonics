"""Compare point-heated thermal energy bounds with projected generators."""
from os_photonics.guided_cycle import example
from os_photonics.guided_resistance import resistance
from os_photonics.guided_orbit_margin import orbit_margin


def compare(power, ratio, fraction):
    data = example()
    for degree, phases, order, n in ((12, 32, 8, 4), (20, 64, 16, 8)):
        spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    frequency_Hz=ratio*1e3**.5/4e-4, incident_W=power,
                    peak_W=power*fraction, degree=degree, phases=phases, order=order)
        inclusion = dict(rounds=12 if power == .2 else 20, guard_K=1e-6, expansion_K=1e-5,
                         inclusion_K=1e-8, max_ratio=.99, segments=256, range_guard_K=1e-7)
        row = resistance(settings=spec, inclusion=inclusion, segments=512)
        print(power, ratio, fraction, degree, row["status"], row["orbit"]["status"], flush=True)
        if row["status"] != "computed":
            continue
        beta = max(row["relative_source"])
        rate = row["rate_upper_per_s"]
        if rate is None:
            print("unresolved", beta)
            continue
        print("beta and rate", beta, max(rate), beta < .9999 and max(rate) < -1.)
        trial = orbit_margin(settings=spec, inclusion=inclusion, film_degree=n,
                             support_degree=3*n, subdivisions=[512])["reports"][0]
        if trial["status"] == "computed":
            slack = min(rate-trial["upper_per_s"])
            print("projection slack", slack, slack >= -1e-4)
        else:
            print("unresolved projection")


if __name__ == "__main__":
    for fraction in (.2, .3, .4, .5, .6, .45):
        compare(.6, 1.75, fraction)
    compare(.2, 1.75, .6)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
