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
