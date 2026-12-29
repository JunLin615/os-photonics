"""Translated coherent heating of an absorbing biaxial film."""
import json
from os_photonics import solve
from os_photonics.subcell import periodic_strip
from os_physics import solve as thermal

case = solve({"task": "examples"})["crystalheat"]
for index, phase in enumerate(([1, 0], [0, 1])):
    case["orders"][1]["jones"][0] = phase
    result = solve(case)["result"]
    heat = result["volume"]
    assert heat["status"] == "mapped"
    flux = sum(o["A"] for o in result["rays"])/2
    assert abs(heat["total_W"]/heat["incident_W"]-flux) < 3e-7
    data = periodic_strip(heat, k_W_mK=1., bath_K=300.)
    answer = thermal(data["problem"])
    rise = [t-300 for t in answer["temperature_K"]]
    nx, _, nz = data["problem"]["grid"]["shape"]
    assert abs(sum(answer["environment_W"])/heat["total_W"]-1) < 1e-6
    mean = sum(rise[:nx])/nx
    predicted = (100e-9-heat["centroid_z_m"]-heat["shift_z_m"])*heat["total_W"]/(1.2e-6*1e-5)
    assert abs(mean-predicted) < 1e-8
    if not index:
        first = rise
        assert max(first[:nx])-min(first[:nx]) > 1e-3
    else:
        shift = nx//8
        residual = max(abs(t-rise[(i//nx)*nx+(i-shift)%nx]) for i, t in enumerate(first))
        assert residual < 1e-7
        print(json.dumps(dict(total_W=heat["total_W"], mean_K=mean, peak_K=max(rise),
                              translation_K=residual, centroid_shift_m=heat["shift_z_m"])))
