"""Steady thermo-optical iteration with the optional OS Physics package."""
import math

from . import session


def steady(case, *, thermal_solve=None):
    """Couple local isotropic, absorbing stacks to a linear thermal network."""
    with session() as solve:
        return _steady(case, thermal_solve, solve)


def _steady(case, thermal_solve, solve):
    if thermal_solve is None:
        from os_physics import solve as thermal_solve
    mesh, rays = case["mesh"], case["rays"]
    if mesh["mesh_frame"] != "bench" or not rays or not case["source"].strip():
        raise ValueError("expected bench-frame rays, mesh and source")
    nodes = mesh["nodes_m"]
    points = [r["point_m"] for r in rays]
    reference = case["reference_K"]
    low, high = case["valid_K"]
    tol = case["tolerance_K"]
    relax = case.get("relaxation", 1)
    steps = case["max_steps"]
    distance = case["max_distance_m"]
    if not (0 < low <= reference <= high and math.isfinite(high)
            and 0 < tol < math.inf and 0 < relax <= 1
            and 0 <= case["power_tolerance_W"] < math.inf
            and 0 <= distance < math.inf and isinstance(steps, int) and steps > 0):
        raise ValueError("invalid temperature or iteration controls")

    transfer = dict(kind="transfer", frame="bench", mesh_frame="bench",
                    source=case["source"], nodes_m=nodes, triangles=mesh["triangles"],
                    tolerance_m=distance, points_m=points)

    def optical(ray, temperature):
        dt = temperature - reference
        layers = []
        for layer in case["stack"]["layers"]:
            if "thermal_index" in layer:
                if any(key in layer for key in ("n", "dn_dK", "dk_dK")):
                    raise ValueError("conflicting thermal index laws")
                spec = layer["thermal_index"]
                planes = spec["planes"]
                if not planes or planes[0]["temperature_K"] > low or planes[-1]["temperature_K"] < high:
                    raise ValueError("temperature planes must span the declared material domain")
                scale = 1 + dt*layer["expansion_per_K"]
                if not (0 < scale < math.inf):
                    raise ValueError("invalid thickness expansion")
                layers.append(dict(n=dict(model="temperature", thermal_index=spec,
                                          temperature_K=temperature),
                                   thickness_nm=layer["thickness_nm"]*scale))
                continue
            n, k = layer["n"]
            layers.append(dict(n=[n + dt*layer["dn_dK"], k + dt*layer["dk_dK"]],
                               thickness_nm=layer["thickness_nm"] *
                               (1 + dt*layer["expansion_per_K"])))
        return dict(task="beam", source=case["source"], rays=[ray],
                    stack=dict(case["stack"], layers=layers))

    temps = [reference] * len(rays)
    history = []
    for step in range(steps):
        results = solve([optical(r, t) for r, t in zip(rays, temps)])
        watts = [item["result"]["heat"]["total_W"] for item in results]
        absorbed = math.fsum(watts)
        mapped = thermal_solve(dict(transfer, operation="power",
                                   power_W=watts, total_W=absorbed))
        if mapped["uncovered_indices"] or mapped["unmapped_W"] != 0:
            raise ValueError("uncovered heat samples")
        network = case["network"]
        thermal = thermal_solve(dict(kind="thermal", power_W=mapped["nodal_power_W"],
                                     links=network["links"], fixed_K=network["fixed_K"]))
        field = thermal_solve(dict(transfer, operation="surface",
                                   temperature_K=thermal["temperature_K"]))
        if field["covered_indices"] != list(range(len(rays))):
            raise ValueError("temperature samples missing or reordered")
        updated = field["temperature_K"]
        if not all(low <= t <= high for t in updated):
            raise ValueError("temperature outside optical material domain")
        residual = max(abs(a-b) for a, b in zip(temps, updated))
        imbalance = absorbed - math.fsum(thermal["sink_W"])
        if abs(imbalance) > case["power_tolerance_W"]:
            raise ValueError("power imbalance exceeds tolerance")
        history.append(dict(step=step, absorbed_W=absorbed, residual_K=residual,
                            imbalance_W=imbalance))
        if residual <= tol or step+1 == steps:
            return dict(status="converged" if residual <= tol else "unresolved",
                        history=history, input=case, optical_temperature_K=temps,
                        returned_temperature_K=updated, heat_W=watts,
                        projection_m=mapped["distance_m"], nodal_W=mapped["nodal_power_W"],
                        nodal_temperature_K=thermal["temperature_K"])
        temps = [a + relax*(b-a) for a, b in zip(temps, updated)]


if __name__ == "__main__":
    import json
    import sys

    print(json.dumps(steady(json.load(sys.stdin)), allow_nan=False))
