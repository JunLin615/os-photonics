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

# Same absorbed W, different standing-wave profiles. The mirror changes
# only the optical load. The back of the film is always thermally sunk.
layer = dict(bias_axis=[0, 0, 1], n_plus=[1.6, .01], n_minus=[1.5, .04],
             n_parallel=1.55, thickness_nm=425)
model = dict(case, wavelength_nm=600, stack=dict(layers=[layer], substrate_n=1),
             source="synthetic biased return", intervals=128)
means = []
for gap in (75, 225):
    port = solve(dict(task="crystalports", mirror_gap_nm=gap, **model["stack"],
                      source=model["source"], wavelength_nm=600))["result"]["return_port"]
    loss = port["component_deficits_W_m"][0]
    order = dict(m=0, jones=[[1, 0], [0, 0]], normal_W_m2=1e7/loss)
    previous = None
    for nz in (8, 16, 32):
        request = dict(model, mirror_gap_nm=gap, orders=[order],
                       volume=dict(model["volume"], shape=[4, nz]))
        out = solve(request)["result"]
        heat = out["volume"]
        assert abs(out["rays"][0]["A"]-loss) < 1e-10
        assert heat["status"] == "mapped" and abs(heat["total_W"]/1.2e-4-1) < 1e-6
        problem = periodic_strip(heat, k_W_mK=1., bath_K=300.)["problem"]
        answer = thermal(problem)
        assert abs(sum(answer["environment_W"])/heat["total_W"]-1) < 1e-6
        mean = sum(answer["temperature_K"][:4])/4-300
        predicted = (212.5e-9-heat["centroid_z_m"]-heat["shift_z_m"])*heat["total_W"]/1.2e-11
        assert abs(mean-predicted) < 1e-7
        error = abs(heat["shift_z_m"])
        assert previous is None or error < .3*previous
        previous = error
        print(json.dumps(dict(gap_nm=gap, cells=nz, loss=loss, total_W=heat["total_W"],
                              centroid_m=heat["centroid_z_m"], mapping_m=error, rise_K=mean)))
    means.append(mean)
assert .39 < means[1]-means[0] < .40
