"""Analytic opaque-film self-heating benchmark, all properties synthetic."""
import json
import math

from os_photonics.feedback import steady

case = dict(
    source="synthetic", reference_K=300, valid_K=[295, 320],
    tolerance_K=1e-8, power_tolerance_W=1e-10, max_steps=20, max_distance_m=1e-9,
    rays=[dict(point_m=[0, 0, 0], band="pump", power_W=2, wavelength_nm=532,
               angle_deg=0, polarization="s")],
    stack=dict(substrate_n=1, layers=[dict(n=[1, 2], thickness_nm=1e6,
               dn_dK=0, dk_dK=0.02, expansion_per_K=0)]),
    mesh=dict(mesh_frame="bench", nodes_m=[[0, 0, 0], [0.001, 0, 0], [0, 0.001, 0]],
              triangles=[[0, 1, 2]]),
    network=dict(fixed_K={"1": 300, "2": 300}, links=[[0, 1, 0.05], [0, 2, 0.05]]),
)
result = steady(case)
# Fresnel R = k²/(4+k²) and 0.1 W/K thermal conductance.
lo, hi = 0, 20
for _ in range(60):
    rise = (lo+hi)/2
    if rise*0.1 < 8/(4+(2+0.02*rise)**2):
        lo = rise
    else:
        hi = rise
assert result["status"] == "converged"
assert math.isclose(result["returned_temperature_K"][0], 300+rise, abs_tol=1e-8, rel_tol=0)
assert steady(dict(case, max_steps=1, relaxation=1e-12))["status"] == "unresolved"
try:
    steady(dict(case, valid_K=[299, 305]))
except ValueError as error:
    assert "domain" in str(error)
else:
    raise AssertionError("extrapolated thermal properties")
print(json.dumps(result))


# Coincident rays share a node but their extinction slopes are opposite.
planes = []
for t in (295, 300, 320):
    shift = .02*(t-300)
    planes.append(dict(temperature_K=t, material=dict(source="synthetic",
        samples=[[532,1,2+shift],[633,1,2-shift]])))
law = dict(source="synthetic opposing slopes", kind="synthetic", planes=planes)
film = dict(thermal_index=law, thickness_nm=1e6, expansion_per_K=0)
rays = [dict(case["rays"][0], power_W=1.5),
        dict(case["rays"][0], wavelength_nm=633, band="signal", power_W=.5)]
coupled = steady(dict(case, rays=rays, stack=dict(substrate_n=1, layers=[film])))
lo, hi = 0., 20.
for _ in range(60):
    x = (lo+hi)/2
    heat = [6/(4+(2+.02*x)**2), 2/(4+(2-.02*x)**2)]
    if sum(heat) > .1*x:
        lo = x
    else:
        hi = x
assert coupled["status"] == "converged"
for temp, predicted, measured in zip(coupled["returned_temperature_K"], heat, coupled["heat_W"]):
    assert abs(temp-300-x) < 1e-8 and abs(predicted-measured) < 1e-9
print(json.dumps(dict(two_line_rise_K=x, absorption_W=heat)))
