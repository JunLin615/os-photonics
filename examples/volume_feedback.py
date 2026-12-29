"""Synthetic two-cell optical absorber on a three-cell thermal grid."""
import json
from os_photonics import solve
from os_photonics.volume_feedback import steady_volume

base = solve({"task": "examples"})["volumegrid"]
case = dict(optical=base["optical"], grid=base["grid"], reference_K=300, valid_K=[295, 310],
            max_steps=10, tolerance_K=1e-8, power_tolerance_W=1e-16)
case["grid"].update(k_W_mK=1, faces={"z-": {"temperature_K": 300}},
                    shape=[1, 1, 3], spacing_m=[2e-8, 2e-8, 4e-8/3])
for cell in case["optical"]["device"]["cells"]:
    cell.update(dn_dK=0, dk_dK=0)

initial = steady_volume(case)
assert initial["status"] == "converged" and len(initial["history"]) == 2
p, q = initial["mapping"]["source_power_W"]
R = (4e-8/3)/4e-16
first = 300+(p+q)*R/2
middle = first+(p/3+q)*R
last = middle+2*q*R/3
expected = [(2*first+middle)/3, (middle+2*last)/3]
assert max(abs(a-b) for a, b in zip(expected, initial["returned_temperature_K"])) < 1e-9

for cell in case["optical"]["device"]["cells"]:
    cell.update(dk_dK=1e-4)
result = steady_volume(case)
assert result["status"] == "converged"
assert result["history"][-1]["absorbed_W"] > initial["mapping"]["total_W"]
for index, cell, temp in zip(result["indices"], case["optical"]["device"]["cells"],
                             result["returned_temperature_K"]):
    assert abs(index[1]-cell["n"][1]-1e-4*(temp-300)) < 1.1e-12
assert steady_volume(dict(case, max_steps=1))["status"] == "unresolved"
try:
    steady_volume(dict(case, valid_K=[295, 300.1]))
except ValueError as error:
    assert "temperature outside" in str(error)
else:
    raise AssertionError("temperature extrapolated")
print(json.dumps(dict(cold_W=p+q, coupled_W=result["mapping"]["total_W"],
                      voxel_K=result["returned_temperature_K"], steps=len(result["history"]),
                      residual_K=result["history"][-1]["residual_K"])))
