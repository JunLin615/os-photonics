"""Two synthetic thermal masses, including heat exchange between layers."""
from math import exp, pi
import json

from os_photonics.pulse_feedback import pulse_drift


def example(substeps, feedback):
    capacity, bath, link = 0.002, 0.004, 0.003
    times = [j*0.4/substeps for j in range(2*substeps+1)]
    network = dict(kind="thermal", integrator="exponential", power_W=[0, 0],
                   times_s=times, capacity_J_K=[capacity]*2, initial_K=[300, 300],
                   links=[[0, 1, link]], convection=[[i, bath, 300] for i in (0, 1)])
    layers = [dict(n=[n, k], thickness_nm=d, dn_dK=0.003*feedback,
                   dk_dK=0.004*feedback, alpha_per_K=1e-5*feedback)
              for n, k, d in [(1.5, 0.04, 140), (1.7, 0.02, 90)]]
    pump = dict(task="pulse", stack=dict(layers=layers, substrate_n=1.3,
                                        angle_deg=0, polarization="s"),
                omega0_rad_fs=2*pi*299.792458/600, domega_rad_fs=0.001,
                amplitudes=[[0.001*exp(-j*j/72), 0] for j in range(-40, 41)])
    case = dict(source="synthetic temperature slopes", width_m=0.003, thermal=network,
                layer_nodes=[0, 1], reference_K=300, valid_K=[299, 310],
                tolerance_J_m=1e-17, tolerance_J=1e-13, pulse=pump,
                counts=[400000//substeps]*substeps+[0]*substeps,
                probe=dict(wavelength_nm=532, angle_deg=45, polarization="p"))
    result = pulse_drift(case)
    trace = result["trace"]
    if not feedback:
        # Independent symmetric and antisymmetric thermal eigenmodes.
        a, b = result["intervals"][0]["optical_power_W"]
        for row in trace:
            def shift(p, g):
                t = row["time_s"]
                return p/g*(1-exp(-g*min(t, 0.4)/capacity))*exp(-g*max(t-0.4, 0)/capacity)
            mean = shift((a+b)/2, bath)
            contrast = shift((a-b)/2, bath+2*link)
            for t, s in zip(row["temperature_K"], (1, -1)):
                assert abs(t-300-mean-s*contrast) < 1e-10
            assert row["probe"] == trace[0]["probe"]
    assert all(v["optical_power_W"] == [0, 0] for v in result["intervals"][substeps:])
    end = trace[substeps]
    drift = end["probe"]["R"]-trace[0]["probe"]["R"]
    print(json.dumps(dict(substeps=substeps, feedback=feedback, hot_K=end["temperature_K"],
                          cooled_K=trace[-1]["temperature_K"], probe_delta_R=drift)))
    return drift


example(1, False)
a, b, c = [example(n, True) for n in (1, 2, 4)]
assert abs(c) > 1e-7 and abs(c-b) < abs(b-a)
