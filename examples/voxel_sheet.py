"""Synthetic volume energy to projected surface and triangle weights."""
import json

from os_photonics import solve
from os_physics import solve as physics

case = solve(dict(task="examples"))["voxelheat"]
data = solve(case)["result"]
assert data["status"] == "projected"
heat, volume = data["heat"], data["volume"]
power = sum(volume["density_W_m3"]) * volume["cell_volume_m3"]
assert power > 0 and abs(heat["total_W"]/power - 1) < 1e-12
assert abs((data["extinction_W"] - data["scattering_W"])/power - 1) < 1e-12
shift = data["projection"]["centroid_shift_m"]
assert abs(shift[2] + 2e-8*volume["power_W"][1]/power) < 1e-20
nodes = [[-1e-8, -1e-8, 0], [1e-8, -1e-8, 0], [1e-8, 1e-8, 0], [-1e-8, 1e-8, 0]]
for triangles, weights in [([[0, 2, 1], [0, 3, 2]], [2, 1, 2, 1]),
                           ([[0, 3, 1], [1, 3, 2]], [1, 2, 1, 2])]:
    result = physics(dict(kind="transfer", operation="footprints", mesh_frame="bench",
                          nodes_m=nodes, triangles=triangles, tolerance_m=1e-12, **heat))
    assert not result["uncovered_indices"]
    q = result["nodal_power_W"]
    assert len(q) == 4 and abs(sum(q)/power - 1) < 1e-10
    # Linear triangle shape functions have mean 1/3, each triangle has half the power.
    error = max(abs(v/power - w/6) for v, w in zip(q, weights))
    assert error < 1e-10
    print(json.dumps(dict(power_W=power, projected_shift_m=shift, node_W=q,
                          max_fraction_error=error)))

# A graded absorber above the dense solver's 64-cell limit. Linear
# triangle interpolation must reproduce x and y, not just constants.
case["device"].update(task="voxeliter", cells=[
    dict(ijk=[i-2, j-2, k], n=[1.4, 0.01+0.002*i])
    for k in range(3) for j in range(5) for i in range(5)])
data = solve(case)["result"]
assert data["status"] == "projected" and data["optical"]["status"] == "converged"
heat, volume = data["heat"], data["volume"]
assert len(heat["points_m"]) == 25 and len(volume["power_W"]) == 75
power = volume["total_W"]
nodes = [[5*x, 5*y, z] for x, y, z in nodes]
result = physics(dict(kind="transfer", operation="footprints", mesh_frame="bench",
                      nodes_m=nodes, triangles=triangles, tolerance_m=1e-12, **heat))
q = result["nodal_power_W"]
assert not result["uncovered_indices"] and abs(sum(q)/power - 1) < 1e-10
center = [sum(node[j]*p for node, p in zip(nodes, q))/power for j in range(3)]
assert center[0] > 5e-9
delta = [a-b for a, b in zip(center, volume["centroid_m"])]
assert max(abs(v) for v in delta[:2]) < 1e-17
assert abs(delta[2] - data["projection"]["centroid_shift_m"][2]) < 1e-17
print(json.dumps(dict(iterative_power_W=power, residual=data["optical"]["residual"],
                      mapped_centroid_m=center, centroid_difference_m=delta)))
