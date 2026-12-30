"""A fixed-thickness pump with temperature-dependent absorption and two sidebands."""
import numpy as np
from os_photonics.guided_feedback import operating_point, harmonic, pump_jacobian, thermal_matrix
from os_photonics.guided_pump import example
from os_photonics.guided_coating import guided_coating


DATA = example()
PUMP = dict(**DATA["pump"], reference_K=300., valid_K=[300., 320.], thickness_nm=101.,
            dn_dK=-.003, dk_dK=.004)
MECH = {k: DATA["material"][k] for k in ("E_Pa", "nu", "mass_per_s", "alpha_per_K", "density_kg_m3")}


def case(n, power):
    return dict(pump=PUMP, incident_W=power, bath_K=300., tolerance_K=1e-10, steps=200,
                thermal=dict(area_m2=1e-8, height_m=1e-4, cap=dict(DATA["cap"], thickness_m=101e-9), count=n,
                             conductivity_W_mK=100., capacity_J_m3K=1e6))


def trial(n, power):
    spec = case(n, power)
    dc = operating_point(**spec)
    print(n, power, dc["status"], dc["steps"], dc["top_K"], dc.get("loop_bound"))
    if dc["status"] != "local":
        return None
    thermal = spec["thermal"]
    loss, jac = dc["fractions"], dc["jacobian_K_inv"]
    cold = pump_jacobian(**PUMP, temperature_K=np.full(n, 300.))[0]
    _, top, _ = thermal_matrix(**thermal, frequency_Hz=0.)
    probe = dict(DATA["coating"], valid_K=PUMP["valid_K"],
                 layers=[dict(DATA["coating"]["layers"][0], thickness_nm=101./n, expansion_per_K=0.)]*n)

    def fields(hz, a, j):
        static = harmonic(**MECH, thermal=thermal, frequency_Hz=0., incident_W=power,
                          peak_W=power, fractions=a, jacobian_K_inv=np.zeros_like(j))
        ripple = harmonic(**MECH, thermal=thermal, frequency_Hz=hz, incident_W=power,
                          peak_W=.01*power, fractions=a, jacobian_K_inv=j)
        # Nonnegative local fluxes and an all-depth steady comparison.
        assert np.all(abs(ripple["power_W"]) <= power*a)
        assert top.real @ (power*a+abs(ripple["power_W"])) <= 20
        optical = guided_coating(**probe, weights=[1.], temperature_K=300.+static["temperature_K"].real[:, None],
                                 temperature_peak_K=ripple["temperature_K"][:, None],
                                 opd_m=[static["opd_m"].real], opd_peak_m=[ripple["opd_m"]])
        return [optical[sign]["total"] for sign in ("positive", "negative")]

    results = []
    for ratio in (.1, .95, 1.75, 3.03):
        hz = ratio*float(np.sqrt(1e3))/4e-4
        results.append([fields(hz, loss, jac), fields(hz, loss, np.zeros_like(jac)),
                        fields(hz, cold, np.zeros_like(jac))])
    return np.array(results)


if __name__ == "__main__":
    for power in (.04, .2, .6):
        rows = [trial(n, power) for n in (8, 16, 32)]
        if any(v is None for v in rows):
            continue
        ref = rows[-1][:, 0]
        resolved = abs(rows[1][:, 0]-ref) <= .005*abs(ref)+1e-11
        controls = np.stack((rows[0][:, 0], rows[-1][:, 1], rows[-1][:, 2]))
        print("ref", ref, "resolved", resolved, "counts",
              (resolved & (abs(controls-ref) <= .01*abs(ref)+1e-11)).sum(axis=(1, 2)))
