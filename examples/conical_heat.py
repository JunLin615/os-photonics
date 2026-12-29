"""Polarization-sensitive periodic volume heating with independent moment audit."""
import json
from math import cos, radians, sqrt
from os_photonics import solve
from os_photonics.subcell import periodic_strip
from os_physics import solve as thermal


def run(sign, z, shift):
    volume = dict(shape=[16, z//2], length_y_m=1e-5, center_m=[0, 0, 0], loss_atol=1e-5)
    field = dict(source="synthetic stripe", incident_W_m2=1e8, probes=[dict(x_nm=10)],
                 jones=[sqrt(.5), [0, sign*sqrt(.5)]], z_intervals=z, volume=volume)
    optical = solve(dict(task="conical", wavelength_nm=600, period_nm=900, angle_deg=25,
                         azimuth_deg=55, thickness_nm=140, fill=.5, ridge_n=[1.5, .03],
                         groove_n=1, harmonics=4, shift_nm=shift, nearfield=field))["result"]
    heat = optical["nearfield"]["volume"]
    assert heat["status"] == "mapped"
    problem = periodic_strip(heat, k_W_mK=1., bath_K=300.)["problem"]
    nx, _, nz = problem["grid"]["shape"]
    response = thermal(problem)
    rise = [t-300 for t in response["temperature_K"]]
    power = heat["total_W"]
    assert abs(sum(response["environment_W"])/power-1) < 1e-6
    mean = sum(rise[:nx])/nx
    reference = (70e-9-heat["centroid_z_m"])*power/(900e-9*1e-5)
    optics = optical["nearfield"]["layers"][0]
    flux_mean = optics["moment"]["flux_moment_nm"]*1e-9*heat["incident_W"]/(900e-9*1e-5)
    assert abs(reference-flux_mean) < 2e-5
    bias = -heat["shift_z_m"]*power/(900e-9*1e-5)
    assert abs(mean-reference-bias) < 1e-8
    print(json.dumps(dict(circular=sign, z=z, shift_nm=shift, total_W=power,
                          flux_l1_W=heat["flux_l1_W"], mean_K=mean, map_bias_K=bias)))
    return power, abs(bias), rise


for sign in (1, -1):
    coarse = run(sign, 8, 0)
    power, bias, first = run(sign, 16, 0)
    assert bias < coarse[1]/3
    _, _, moved = run(sign, 16, 450)
    assert max(abs(v-moved[i+(16 if i % 32 < 16 else -16)]) for i, v in enumerate(first)) < 1e-7
    if sign == 1:
        plus = power
    else:
        assert .007 < plus/power-1 < .01


# Compare differential temperature without receiver aliasing. Mean rise
# is incident normal irradiance times the rear-referenced moment over k.
factor = 1e8*cos(radians(25))*1e-9*1e6
for h in (2, 4, 6, 8):
    inputs = []
    for sign in (1, -1):
        field = dict(source="synthetic stripe", incident_W_m2=1e8, probes=[dict(x_nm=10)],
                     jones=[sqrt(.5), [0, sign*sqrt(.5)]], z_intervals=32, x_intervals=64)
        inputs.append(dict(task="conical", wavelength_nm=600, period_nm=900, angle_deg=25,
                           azimuth_deg=55, thickness_nm=140, fill=.5, ridge_n=[1.5, .03],
                           groove_n=1, harmonics=h, nearfield=field))
    left, right = [r["result"]["nearfield"]["layers"][0]["moment"] for r in solve(inputs)]
    delta = {k: (left[k]-right[k])*factor for k in left}
    flux = delta["flux_moment_nm"]
    assert abs(delta["difference_nm"]) < 1.2
    assert abs(delta["flux_change_nm"]) < .04
    assert (flux < 0) == (h == 2)
    if h == 8:
        assert 140 < flux < 160 and abs(flux-last) > 20
    last = flux
    print(json.dumps(dict(harmonics=h, differential_uK={k[:-3]: v for k, v in delta.items()})))
