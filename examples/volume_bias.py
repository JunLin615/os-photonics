"""Separate optical iteration residual from receiver grid bias."""
import json

from os_photonics import solve
from os_photonics.volume_feedback import steady_volume

base = solve({"task": "examples"})["volumegrid"]
optical = base["optical"]
cells = optical["device"]["cells"]
for cell in cells:
    cell.update(dn_dK=0, dk_dK=1e-4)
R = 20e-9 / 4e-16  # h/(k A), k = 1 W/(m K)


def exact_mean(p, q):
    """Integrate two quadratics with a fixed bottom and insulated top."""
    return [300 + R*(p/3 + q/2), 300 + R*(p/2 + 4*q/3)]


# Independent thermal update with the same optical solver.
temperatures = [300, 300]
for iteration in range(12):
    updated = [dict(ijk=c["ijk"], n=[c["n"][0], c["n"][1]+(t-300)*c["dk_dK"]])
               for c, t in zip(cells, temperatures)]
    request = dict(optical, task="voxelheat", device=dict(optical["device"], cells=updated))
    volume = solve(request)["result"]["volume"]
    next_t = exact_mean(*volume["power_W"])
    residual = max(abs(x-y) for x, y in zip(next_t, temperatures))
    temperatures = next_t
    if residual < 1e-11:
        break
assert residual < 1e-11
reference = volume["total_W"]
print(json.dumps(dict(exact_layer_mean_K=temperatures, reference_W=reference)))

previous = None
for m in (1, 2, 4, 8):
    grid = dict(base["grid"], shape=[1, 1, 2*m], spacing_m=[2e-8, 2e-8, 2e-8/m],
                k_W_mK=1, faces={"z-": {"temperature_K": 300}})
    case = dict(optical=optical, grid=grid, reference_K=300, valid_K=[295, 310],
                max_steps=12, tolerance_K=1e-9, power_tolerance_W=1e-16)
    result = steady_volume(case)
    assert result["status"] == "converged"
    p, q = result["mapping"]["source_power_W"]
    observed = result["returned_temperature_K"]
    # Frozen power isolates the finite-volume layer averaging error.
    for actual, expected, local in zip(observed, exact_mean(p, q), (p, q)):
        assert abs(actual-expected-R*local/(6*m*m)) < 1e-9
    top_rise = result["thermal_temperature_K"][-1] - 300
    assert abs(top_rise-R*(p/2+1.5*q)) < 1e-9
    error = max(abs(x-y) for x, y in zip(observed, temperatures))
    bias = p+q-reference
    if previous:
        assert 3.9 < previous[0]/error < 4.1
        assert 3.9 < previous[1]/bias < 4.1
    previous = error, bias
    print(json.dumps(dict(bins_per_voxel=m, max_temperature_error_K=error,
                          coupled_bias_W=bias, iteration_K=result["history"][-1]["residual_K"])))
assert error < 0.0034 and 0 < bias < 7e-13
