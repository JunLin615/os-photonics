"""Static point heat and force on one linear solid, observed by a weak probe."""
from math import fsum

from . import solve


def film_probe(loads, *, structure, triangles, conductivity_W_mK, bath_nodes, reference_K,
               observe, area_m2, wavelength_nm, tolerance_m, max_angle_deg, run=solve,
               physics=None):
    """Compare two single-path controls with a joint reflected wavefront."""
    if physics is None:
        from os_physics import solve as physics

    heat, force = loads["heat"], loads["force"]
    if (heat["frame"] != "bench" or structure["frame"] != "bench" or
            any(heat[key] != force[key] for key in ("points_m", "frame", "source"))):
        raise ValueError("expected common bench points and provenance")
    keys = {"nodes_m", "frame", "tetrahedra", "materials", "material_ids", "fixed", "order"}
    if set(structure)-keys or structure.get("order", 1) != 1:
        raise ValueError("expected unloaded linear tetrahedra with fixed constraints")
    nodes = structure["nodes_m"]
    if (not observe or not bath_nodes or len(set(observe)) != len(observe) or
            any(type(i) is not int or not 0 <= i < len(nodes)
                for ids in (observe, bath_nodes) for i in ids)):
        raise ValueError("expected bath nodes and distinct optical node indices")
    selection = dict(target_normals=loads["target_normals"], max_angle_deg=max_angle_deg)
    if selection["target_normals"] is None or max_angle_deg is None:
        raise ValueError("supply oriented patch selection")
    mapped = physics(dict(kind="transfer", operation="force", mesh_frame="bench",
                          nodes_m=nodes, triangles=triangles, tolerance_m=tolerance_m,
                          **selection, **force))
    if mapped["uncovered_indices"] or mapped["multiple_indices"]:
        raise ValueError("incomplete or ambiguous force coverage")
    loaded = dict(structure, loads_N=mapped["loads_N"])
    joint = physics(dict(kind="assembly", structure=loaded, absorption=dict(heat, **selection),
                         triangles=triangles, conductivity_W_mK=conductivity_W_mK,
                         fixed_K={str(i): reference_K for i in bath_nodes}, reference_K=reference_K,
                         observe=observe, tolerance_m=tolerance_m))
    projection = joint["projection"]
    if (projection["uncovered_indices"] or projection["multiple_indices"] or
            projection["triangle_indices"] != mapped["triangle_indices"]):
        raise ValueError("power and force require the same unique receiving triangles")
    results = dict(joint=joint["structure"],
                   heat=physics(dict(structure, kind="solid",
                                     delta_K=[t-reference_K for t in joint["temperature_K"]])),
                   force=physics(dict(loaded, kind="solid")))
    probe = dict(task="wavefront", source=heat["source"], frame="bench",
                 points_m=[nodes[i] for i in observe], area_m2=area_m2, wavelength_nm=wavelength_nm)
    probes = [dict(probe, displacement_m=[result["displacement_m"][i] for i in observe])
              for result in results.values()]
    waves = {name: row["result"] for name, row in zip(results, run(probes))}
    error = max(abs(j-h-f) for j, h, f in zip(*(waves[name]["opd_m"] for name in results)))
    covariance = fsum(w*h*f for w, h, f in zip(area_m2, waves["heat"]["residual_m"],
                                               waves["force"]["residual_m"]))/fsum(area_m2)
    return dict(wavefront=waves, opd_closure_m=error, plane_removed_cross_m2=2*covariance,
                temperature_K=joint["temperature_K"], balance_W=joint["balance_W"],
                residual_W=joint["residual_W"], power_projection=projection, force_projection=mapped,
                residual_N={k: v["residual_N"] for k, v in results.items()},
                joint_reaction_N=[fsum(col) for col in zip(*joint["structure"]["reaction_N"])])


def projection_error(mapping, probe):
    """Compare mapped nodal weights in the same reference mesh and node order."""
    from math import hypot
    from .film_loads import _finite, _vector

    expected = mapping["nodal_reference"]
    h, f = probe["power_projection"], probe["force_projection"]
    power, force = h["nodal_power_W"], f["loads_N"]
    count = len(expected["nodal_power_W"])
    if (len(power) != count or len(force) != count
            or not all(map(_finite, power)) or not all(_vector(v, 3) for v in force)):
        raise ValueError("need loads in the receiver node order")
    dp = [p-q for p, q in zip(power, expected["nodal_power_W"])]
    df = [[x-y for x, y in zip(a, b)] for a, b in zip(force, expected["loads_N"])]
    return dict(delta_W=dp, delta_N=df, power_l1_W=fsum(map(abs, dp)),
                force_norm_sum_N=fsum(hypot(*v) for v in df))


def patch_probe(*, source, footprint, flux_W_m2, traction_Pa, normal_z, origin_m, **model):
    """Replay a fully covered finite patch, auditing the mixed shape products."""
    from .patch_loads import patch_loads

    structure = model["structure"]
    receiver = dict(frame=structure["frame"], nodes_m=structure["nodes_m"],
                    triangles=model["triangles"])
    mapping = patch_loads(source=source, footprint=footprint, receiver=receiver,
                          flux_W_m2=flux_W_m2, traction_Pa=traction_Pa,
                          normal_z=normal_z, origin_m=origin_m)
    if mapping["status"] != "full":
        return dict(status="incomplete", mapping=mapping, probe=None)
    probe = film_probe(mapping["covered_loads"], **model)
    if probe["power_projection"]["triangle_indices"] != mapping["receiver_faces"]:
        raise ValueError("receiver faces changed after point projection")
    return dict(status="computed", mapping=mapping, probe=probe,
                projection_error=projection_error(mapping, probe))
