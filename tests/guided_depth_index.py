"""Cold Airy quadrature, hot feedback, mesh exhaustion and material limits."""
import numpy as np
from os_photonics.guided_cycle import example
from os_photonics.guided_depth_index import depth_index
from os_photonics.guided_feedback import operating_point


def check():
    data = example()
    pump = dict(data["pump"], dn_dK=0., dk_dK=0.)
    thermal = data["thermal"]
    options = dict(nodes=33, tolerance=1e-9, max_nodes=2049)
    args = dict(bath_K=300., thermal=thermal, pump=pump)
    # Airy forward and backward amplitudes, then the static Green weight.
    n, rear = complex(*pump["n"]), pump["substrate_n"]
    k = 2*np.pi*pump["thickness_nm"]/pump["wavelength_nm"]
    rho = (n-rear)/(n+rear)*np.exp(2j*k*n)
    forward = 2/(1+n+(1-n)*rho)

    def electric(x):
        phase = np.exp(1j*k*n*x)
        return forward*(phase+rho/phase)

    x, w = np.polynomial.legendre.leggauss(32)
    x = (1+x)/2
    fractions = w/2*k*(n*n).imag*abs(electric(x))**2
    cap = thermal["cap"]
    resistance = ((1-x)*cap["thickness_m"]/cap["conductivity_W_mK"]+cap["contact_m2K_W"]
                  +thermal["height_m"]/thermal["conductivity_W_mK"])/thermal["area_m2"]
    for power in (.04, .2, .6):
        row = depth_index(**args, **options, incident_W=power)
        assert row["status"] == "computed"
        assert abs(row["top_K"]-300-power*(fractions @ resistance)) <= 1e-6
        assert abs(row["absorbed_W"]-power*fractions.sum()) <= 1e-9
        np.testing.assert_allclose(row["electric"], electric(row["depth_m"]/cap["thickness_m"]),
                                   atol=1e-9, rtol=0)
    failed = depth_index(**args, incident_W=.2, **dict(options, max_nodes=33))
    assert failed["status"] == "unresolved"
    hot = dict(args, incident_W=.2, pump=data["pump"])
    fine = depth_index(**hot, **options)
    assert fine["status"] == "computed"
    for count in (8, 32):
        approx = operating_point(**dict(hot, thermal=dict(thermal, count=count)), steps=200, tolerance_K=1e-10)
        assert approx["status"] == "local"
        assert abs(approx["top_K"]-fine["top_K"]) <= 1e-5
        assert (abs(.2*sum(approx["fractions"])-fine["absorbed_W"]) <= 1e-7) == (count == 32)
    limit = depth_index(**dict(hot, pump=dict(data["pump"], valid_K=[300., 303.])), **options)
    assert limit["status"] == "unresolved_range" and "absorbed_W" not in limit


if __name__ == "__main__":
    check()
