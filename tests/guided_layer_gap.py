"""Compare through-depth reconstruction to reciprocal sheet readout."""
import numpy as np
from os_photonics.guided_cap import cap_response
from os_photonics.guided_cycle import example
from os_photonics.guided_lateral import _project
from os_photonics.guided_layer_gap import _faces, layer_gap
from os_photonics.guided_feedback import pump_jacobian


def check():
    data = example()
    thermal = dict(data["thermal"], count=3)
    cap = thermal["cap"]
    f, length = 1e5, 1e-4
    q = np.array([[[.02, .03, .04], [.005, .002, .005]],
                  [[.01j, .012, .008j], [-.002, .001j, .0002]]])
    m = np.arange(129)
    basis, project = _project(thermal, length, 2, 128, [0., f], [0., .35, 1.])
    mean = project(q)
    source = (q.transpose(0, 2, 1) @ basis.T)*(1.+(m != 0))
    front, back, _, _ = _faces(mean, source, thermal, f, length)
    lateral = (np.pi*m/length)**2
    for j in (0, 1):
        omega = j*2*np.pi*f
        a = length*np.sqrt(lateral+1j*omega*1e6/100.)
        for i in range(4):
            r = cap_response(**cap, support_argument=a, support_resistance=length/100.,
                             lateral_per_m2=lateral, omega=omega, slices=3,
                             source_depth_m=cap["thickness_m"]*(i/3))
            ref = (source[j]*list(r["slices_m2K_W"])).sum(axis=0)/thermal["area_m2"]
            if i < 3:
                np.testing.assert_allclose(front[j, i]+mean[j, i], ref, atol=1e-12, rtol=0.)
            if i > 0:
                np.testing.assert_allclose(back[j, i-1]+mean[j, i-1], ref, atol=1e-12, rtol=0.)
    # Uniform DC film with exactly quadratic temperature in each cell.
    pump = dict(data["pump"], dn_dK=0., dk_dK=0.)
    power = .1*pump_jacobian(**pump, temperature_K=[300.]*3)[0]
    result = layer_gap(thermal=thermal, pump=pump, incident_W=[.1], peak_W=[0.], modes=4,
                       frequency_Hz=f, length_m=length, power_W=power[None, None, :],
                       edges=[0., 1.], radius_K=.01, phases=512, intervals=8,
                       bath_K=300., pump_strip=.1)
    exact = (np.cumsum(power)/2-power/6)*cap["thickness_m"]/(3*cap["conductivity_W_mK"]*thermal["area_m2"])
    assert result["status"] == "bounded"
    assert np.all(result["feedback_K"][0] <= exact)
    assert np.all(exact <= result["feedback_K"][1])


if __name__ == "__main__":
    check()
