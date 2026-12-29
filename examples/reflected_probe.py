"""Synthetic coherent heating to a reflected probe. SI in the bench frame."""
import json

from os_photonics import solve
from os_physics import solve as physics


def evaluate(grid, subdivisions):
    request = solve({"task": "examples"})["pupilheat"]
    request.update(origin_m=[2e-7, 2e-7, 0], subdivisions=subdivisions)
    request["device"].update(dx_nm=400, dy_nm=400, ex=[[[0, 0]]*4],
                             ey=[[[a*1e6, 0] for a in (2.6, 2.8, 1.4, 1.2)]])
    heat = solve(request)["result"]["heat"]
    mesh = physics(dict(kind="mesh", shape=[4*grid, 2*grid, grid],
                        size_m=[1.6e-6, 4e-7, 2e-7], frame="bench"))
    fixed = mesh["node_sets"]["x-"]
    cells = mesh["tetrahedra"]
    nodes = mesh["nodes_m"]
    structure = dict(nodes_m=nodes, tetrahedra=cells, material_ids=[0]*len(cells),
                     materials=[dict(E_Pa=130e9, nu=0.27, alpha_per_K=2.6e-6)],
                     frame="bench", fixed=[3*i+j for i in fixed for j in range(3)])
    # Same fifteen locations for both meshes, with trapezoidal area weights.
    ids = [j*grid*(4*grid+1)+i*grid for j in range(3) for i in range(5)]
    area = [4e-7*2e-7*x*y for y in (0.5, 1, 0.5) for x in (0.5, 1, 1, 1, 0.5)]
    points = [nodes[i] for i in ids]
    assert all(p[2] == 0 for p in points)
    model = dict(kind="assembly", structure=structure, observe=ids, absorption=heat,
                 triangles=mesh["faces"]["z-"], reference_K=300, conductivity_W_mK=[150],
                 tolerance_m=1e-12, fixed_K={str(i): 300 for i in fixed})
    equilibrium = physics(model)
    assert not equilibrium["projection"]["uncovered_indices"]
    assert abs(equilibrium["balance_W"]) < 1e-12
    displacement = equilibrium["structure"]["displacement_m"]
    result = solve(dict(task="wavefront", wavelength_nm=532, frame="bench",
                        source="synthetic thermoelastic calculation", points_m=points,
                        displacement_m=[displacement[i] for i in ids], area_m2=area))["result"]
    assert result["plane_removed"]["rms_m"] <= result["piston_removed"]["rms_m"]
    assert abs(result["area_m2"] - 6.4e-13) < 1e-25
    return dict(grid=grid, subdivisions=subdivisions, absorbed_W=heat["total_W"],
                gradient=result["gradient"], piston_m=result["piston_m"],
                residual_rms_m=result["plane_removed"]["rms_m"])


for mesh_scale in (1, 2):
    for quadrature in (1, 4):
        print(json.dumps(evaluate(mesh_scale, quadrature)))
