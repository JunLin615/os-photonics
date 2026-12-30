"""Compare a continuum support with mesh OPD using a shared harmonic flux."""
import numpy as np
from os_physics import solve
from os_photonics.guided_adjoint import guided_modulation
from os_photonics.guided_cycle import example
from os_photonics.guided_periodic import periodic
from os_photonics.guided_replay import replay, motion_bands
from os_photonics.patch_loads import patch_loads
from guided_layers import layered, RHO, DAMPING, F0, L
from patch_observable import rectangle


def support(n, frequencies, port=False):
    data = layered(n, "uniform")
    receiver = dict(frame="bench", nodes_m=data["structure"]["nodes_m"], triangles=data["triangles"])
    mapped = patch_loads(source="unit heat shape", footprint=rectangle(0, L, L), receiver=receiver,
                         flux_W_m2=[1/L**2]*4, traction_Pa=[[0.]*3]*4, normal_z=-1, origin_m=[0]*3)
    assert mapped["status"] == "full"
    loads = mapped["covered_loads"]
    transfer = solve(dict(kind="transfer", operation="power", mesh_frame="bench",
                          nodes_m=receiver["nodes_m"], triangles=data["triangles"],
                          tolerance_m=1e-12, max_angle_deg=.1, target_normals=loads["target_normals"],
                          **loads["heat"]))
    assert not transfer["multiple_indices"] and not transfer["uncovered_indices"]
    weights = np.asarray(transfer["nodal_power_W"])[data["observe"]]
    np.testing.assert_allclose(weights, data["opd_weights"], atol=1e-12, rtol=0.)
    rows = guided_modulation(**data, frequencies_Hz=frequencies, capacity="consistent",
                             field_power_W=weights.tolist() if port else None,
                             inertia=dict(density_kg_m3=[RHO], mass_per_s=DAMPING, stiffness_s=0))["rows"]
    factors = np.array([weights @ row["real"]["heat_per_W"]+1j*(weights @ row["imag"]["heat_per_W"])
                        for row in rows])
    if not port:
        return factors
    def impedance(row):
        t, u = np.asarray(row["fields"]["temperature_K"])
        return weights @ (t+1j*u)[data["observe"]]
    return dict(frequency_Hz=frequencies, impedance_K_W=np.array([impedance(row) for row in rows]),
                opd_m_W=factors)


def study(ratio):
    data = example()
    thermal = dict(data["thermal"], count=8)
    shared = dict(thermal=thermal, frequency_Hz=ratio*F0, bath_K=data["bath_K"], coating=data["coating"],
                  **data["mechanics"])
    p = periodic(**shared, pump=data["pump"], incident_W=data["incident_W"], peak_W=data["peak_W"],
                 **data["solve"])
    assert p["status"] == "computed"
    r = replay(**shared, power_W=p["power_W"], subdivisions=4, phases=64)
    assert r["status"] == "computed"
    absorbed = p["power_W"].sum(axis=1)
    frequencies = [i*ratio*F0 for i in range(len(absorbed))]
    storage = 2j*np.pi*np.asarray(frequencies)*101e-9*1e-8*1.7e6*p["temperature_rise_K"].mean(axis=1)
    np.testing.assert_allclose(absorbed-r["support_W"], storage, atol=1e-15, rtol=0.)
    print(ratio, "absorbed and transmitted", absorbed[:3], r["support_W"][:3])

    def read(opd):
        return motion_bands(reflection=r["reflection"], opd_m=opd, wavelength_nm=633., orders=[1,-1,2,-2])
    ref = read(r["opd_m"])
    for n in (8, 16, 32):
        factors = support(n, frequencies)
        for source, powers in (("transmitted", r["support_W"]), ("absorbed", absorbed)):
            path = factors*powers
            result = read(path)
            errors = path[:3]-r["opd_m"][:3]
            print(n, source, "OPD", errors, abs(errors) <= .05*abs(r["opd_m"][:3])+1e-20)
            for key in ("change", "total"):
                delta = result[key]-ref[key]
                print(key, delta, abs(delta) <= .01*abs(ref[key])+1e-11)


if __name__ == "__main__":
    for ratio in (.5, 1.75):
        study(ratio)
