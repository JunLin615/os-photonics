"""Compare distributed thermal energy bounds with projected generators."""
from os_photonics.guided_cycle import example
from os_photonics.guided_distributed import distributed
from os_photonics.guided_galerkin import _basis


def projected(thermal, degree, n, upper):
    import numpy as np
    from scipy.linalg import block_diag
    from numpy.polynomial.legendre import leggauss, legvander
    cap = thermal["cap"]
    area = thermal["area_m2"]
    mf, kf, f = _basis(n, False)
    ms, ks, s = _basis(3*n, True)
    a, b = cap["thickness_m"], thermal["height_m"]
    mass = area*block_diag(a*cap["capacity_J_m3K"]*mf, b*thermal["capacity_J_m3K"]*ms)
    jump = np.r_[f[-1], -s[0]]
    stiffness = area*(block_diag(cap["conductivity_W_mK"]*kf/a, thermal["conductivity_W_mK"]*ks/b)
                      +np.outer(jump, jump)/cap["contact_m2K_W"])
    nodes = -np.cos(np.pi*np.arange(degree+1)/degree)
    x, w = leggauss(degree+1)
    cardinal = legvander(x, degree) @ np.linalg.inv(legvander(nodes, degree))
    values = legvander(nodes, n)
    moments = (cardinal.T*(w/2)) @ legvander(x, n)
    basis = np.pad(np.vstack((values, moments)), ((0, 0), (0, 3*n)))
    inv = np.linalg.inv(np.linalg.cholesky(mass))
    return np.linalg.eigvalsh(inv @ (basis.T @ upper @ basis-stiffness) @ inv.T)[:, -1]


def compare(power, ratio, fraction):
    data = example()
    for degree, phases, order, n in ((12, 32, 8, 4), (20, 64, 16, 8)):
        spec = dict(pump=data["pump"], thermal=data["thermal"], bath_K=data["bath_K"],
                    frequency_Hz=ratio*1e3**.5/4e-4, incident_W=power,
                    peak_W=power*fraction, degree=degree, phases=phases, order=order)
        inclusion = dict(rounds=12 if power == .2 else 20, guard_K=1e-6, expansion_K=1e-5,
                         inclusion_K=1e-8, max_ratio=.99, segments=256, range_guard_K=1e-7)
        row = distributed(settings=spec, inclusion=inclusion, segments=512)
        print(power, ratio, fraction, degree, row["status"], row["orbit"]["status"], flush=True)
        if row["status"] != "computed":
            continue
        beta = max(row["relative_source"])
        rate = row["rate_upper_per_s"]
        if rate is None:
            print("unresolved", beta)
            continue
        print("beta and rate", beta, max(rate), beta < .9999 and max(rate) < -1.)
        slack = min(rate-projected(spec["thermal"], degree, n, row["upper_form"]))
        print("projection slack", slack, slack >= -1e-4)


if __name__ == "__main__":
    for fraction in (.2, .3, .4, .5, .6, .45):
        compare(.6, 1.75, fraction)
    compare(.2, 1.75, .6)
    for ratio in (.1, .5):
        compare(.6, ratio, .6)
