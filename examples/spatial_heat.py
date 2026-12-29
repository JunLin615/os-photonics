"""Project a nonuniform periodic optical heat source onto two triangles."""
import json
import math

from os_photonics import solve
from os_physics import solve as physics

request = solve({"task": "examples"})["pupilheat"]
request["origin_m"] = [2e-7, 2e-7, 0]
request["device"].update(dx_nm=400, dy_nm=400, ex=[[[0, 0]]*4],
                         ey=[[[a*1e6, 0] for a in (2.6, 2.8, 1.4, 1.2)]])
length, width = 1.6e-6, 4e-7
nodes = [[0, 0, 0], [length, 0, 0], [length, width, 0], [0, width, 0]]
mesh = dict(kind="transfer", operation="power", mesh_frame="bench",
            nodes_m=nodes, triangles=[[0, 1, 2], [0, 2, 3]], tolerance_m=1e-12)
loads = []
for resolution in (1, 2, 4, 8):
    field = solve(dict(request, subdivisions=resolution))["result"]
    heat = field["heat"]
    mapping = physics(dict(mesh, **heat))
    p = mapping["nodal_power_W"]
    assert not mapping["uncovered_indices"]
    assert abs(mapping["balance_error_W"]) < 1e-15
    assert abs(field["balance_error_W"]) < 1e-15
    assert abs(sum(p)-0.00140238385819538) < 1e-15
    centroid = [sum(q*v[j] for q, v in zip(p, nodes))/sum(p) for j in range(3)]
    assert math.dist(centroid, field["centroid_m"]) < 1e-16
    # Linear shape function of the shared upper-right node.
    expected = sum(q*min(x/length, y/width)
                   for q, (x, y, _) in zip(heat["power_W"], heat["points_m"]))
    assert abs(p[2]-expected) < 1e-15
    loads.append(p[2])
    print(json.dumps(dict(subdivisions=resolution, total_W=sum(p), node2_W=p[2],
                          max_distance_m=mapping["max_distance_m"], centroid_m=centroid)))
changes = [abs(a-b) for a, b in zip(loads, loads[1:])]
assert changes[2] < changes[1] < changes[0]
