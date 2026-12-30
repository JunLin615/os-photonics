"""Check the thermal slice integrals and signed optical perturbations."""
import numpy as np
from os_photonics import solve
from os_photonics.guided_cap import cap_response
from os_photonics.guided_coating import guided_coating


def conduction():
    for b in (0., 1+.5j, 3+3j):
        # Use identical media, unit thickness each, unit conductivity.
        z = complex(b)
        r = cap_response(support_argument=z, support_resistance=1., lateral_per_m2=(z*z).real,
                         omega=(z*z).imag, thickness_m=1., conductivity_W_mK=1., capacity_J_m3K=1.,
                         contact_m2K_W=0., slices=7)
        nodes, weights = np.polynomial.legendre.leggauss(24)
        for i, value in enumerate(r["slices_m2K_W"]):
            s = 2-(i+.5+.5*nodes)/7
            exact = np.sinh(z*s)/(z*np.cosh(2*z)) if z else s
            np.testing.assert_allclose(value, weights @ exact/2, rtol=1e-12)


def film():
    layers = [dict(n=1.8, dn_dK=.001, thickness_nm=80., expansion_per_K=.0001),
              dict(n=1.5, dn_dK=-.002, thickness_nm=170., expansion_per_K=.0003)]
    temp, ac = np.array([302., 301.]), np.array([1.+2j, .3-.8j])
    result = guided_coating(wavelength_nm=633., substrate_n=1.52, layers=layers, reference_K=300.,
                            valid_K=[290., 310.], weights=[1.], temperature_K=temp[:, None],
                            temperature_peak_K=ac[:, None], opd_m=[0.], opd_peak_m=[0.])
    def configuration(t):
        return dict(task="film", wavelength_nm=633., angle_deg=0., polarization="s", substrate_n=1.52,
                    layers=[dict(n=m["n"]+m["dn_dK"]*dt,
                                 thickness_nm=m["thickness_nm"]*(1+m["expansion_per_K"]*dt))
                            for m, dt in zip(layers, t-300)])
    step = .001
    queries = [configuration(temp+c*step*d) for d in (ac.real, ac.imag) for c in (1, -1)]
    values = []
    for q, r in zip(queries, solve(queries)):
        shift = 250-sum(m["thickness_nm"] for m in q["layers"])
        values.append(complex(*r["result"]["r"])*np.exp(4j*np.pi*shift/633))
    real, imag = (np.array(values[::2])-values[1::2])/(2*step)
    for label, sign in (("positive", 1), ("negative", -1)):
        assert abs(result[label]["total"]-(real+sign*1j*imag)/2) < 1e-10


if __name__ == "__main__":
    conduction()
    film()
