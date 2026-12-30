"""Check continuous-phase upper rates conditional on a prescribed temperature range."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_green_cycle import green_cycle, _shifted


def support_check(data):
    t = data["thermal"]
    r = t["height_m"]/(t["area_m2"]*t["conductivity_W_mK"])
    c = t["height_m"]*t["area_m2"]*t["capacity_J_m3K"]
    n = 64
    # Linear elements on the support. Remove the bath node.
    a = np.eye(n)-np.eye(n, k=1)
    k = n/r*(a.T @ a)
    m = c/(6*n)*(4*np.eye(n)+np.eye(n, k=1)+np.eye(n, k=-1))
    m[0, 0] *= .5
    for rate in (0., 1e3, 1e4, 1e5):
        exact = _shifted(r, c, rate)
        value = np.linalg.solve(k+rate*m, np.eye(n)[0])[0]
        print("support", rate, exact, value, abs(value/exact-1) <= .001)


if __name__ == "__main__":
    data = example()
    support_check(data)
    for interval in ([300., 320.], [303., 305.], [316., 320.]):
        for n in (16, 64):
            for power, fraction in [(.2, .6)]+[(.6, f) for f in (.2, .3, .4, .45, .5, .6)]:
                for divisions in (32, 128):
                    row = green_cycle(pump=data["pump"], thermal=data["thermal"], interval_K=interval,
                                      segments=n, incident_W=power, peak_W=power*fraction, divisions=divisions)
                    if row["status"] == "computed":
                        print(interval, n, power, fraction, divisions, row["maximum_per_s"],
                              row["average_per_s"], row["average_per_s"] < -1.)
                    else:
                        print(interval, n, power, fraction, divisions, row["status"])
    for n in (64, 128, 256):
        for divisions in (128, 512, 2048):
            row = green_cycle(pump=data["pump"], thermal=data["thermal"], interval_K=[300., 320.],
                              segments=n, incident_W=.6, peak_W=.36, divisions=divisions)
            print("extra", n, divisions, row["average_per_s"], row["average_per_s"] < -1.)
