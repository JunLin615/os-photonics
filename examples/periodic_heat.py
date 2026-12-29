"""Translation of a unit cell should only translate its temperature."""
import json
import math
from os_photonics import solve
from os_photonics.subcell import periodic_strip
from os_physics import solve as physics


def run(pol, h, shift):
    source = dict(source="synthetic", incident_W_m2=1e8, length_y_m=1e-5, center_m=[0, 0, 0])
    layers = [dict(thickness_nm=80, fill=.5, shift_nm=shift, ridge=dict(n=1.3, sigma_S_m=4000),
                   groove=dict(n=1)), dict(thickness_nm=40, fill=1, ridge=dict(n=1.5, sigma_S_m=2000),
                                           groove=dict(n=1))]
    result = solve(dict(task="harmonic", wavelength_nm=600, period_nm=480, spacing_nm=h,
                        angle_deg=15, polarization=pol, layers=layers, absorption=source))["result"]
    heat = result["absorption"]
    incident = source["incident_W_m2"]*source["length_y_m"]*480e-9*math.cos(math.radians(15))
    total = heat["total_W"]
    assert abs(total-incident*result["A"]) < 1e-10*incident
    assert abs(heat["flux_error_W"]) < 1e-10*incident
    bath, conductivity = 300., 1.
    data = periodic_strip(heat, k_W_mK=conductivity, bath_K=bath)
    problem = data["problem"]
    grid = problem["grid"]
    nx, _, nz = grid["shape"]
    dx, length, dz = grid["spacing_m"]
    power = [q*dx*length*dz for q in grid["generation_W_m3"]]
    assert abs(sum(power)-total) < 1e-10*total
    assert abs(sum(power[:nx*round(80e-9/dz)])-heat["layer_W"][0]) < 1e-10*total
    answer = physics(problem)
    insulated = physics(dict(problem, links=[]))
    assert abs(sum(answer["environment_W"])/total-1) < 1e-6
    rise = [x-bath for x in answer["temperature_K"]]
    moment = sum((nz-.5-i//nx)*dz*p for i, p in enumerate(power))
    assert abs(sum(rise[:nx])/nx-moment/(conductivity*nx*dx*length)) < 1e-8
    return dict(rise=rise, insulated=[x-bath for x in insulated["temperature_K"]],
                total_W=total, nx=nx)


for pol in ("s", "p"):
    for h in (40, 20):
        first, shifted = [run(pol, h, offset) for offset in (0, 120)]
        assert abs(first["total_W"]/shifted["total_W"]-1) < 1e-10
        n = first["nx"]
        def error(key):
            return max(abs(t-shifted[key][i//n*n+(i+n//4)%n])
                       for i, t in enumerate(first[key]))
        print(json.dumps(dict(periodic_heat=pol, pitch_nm=h, power_W=first["total_W"],
                              peak_K=max(first["rise"]), shift_error_K=error("rise"),
                              insulated_error_K=error("insulated"))))
        assert error("rise") < 1e-7 and error("insulated") > 1e-4
