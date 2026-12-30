"""Finite patch heat and traction against analytic moments and OS Physics."""
from math import dist, isclose, hypot
from os_photonics.film_loads import film_loads
from os_photonics.patch_loads import patch_loads
from os_physics import solve


def square(width, shift=0):
    return dict(frame="bench", nodes_m=[[shift, 0, 0], [shift+width, 0, 0],
                                         [shift+width, 1, 0], [shift, 1, 0]],
                triangles=[[0, 3, 1], [1, 3, 2]])


def compare(case):
    result = patch_loads(**case)
    def compact(mesh):
        return dict(nodes_m=mesh["nodes_m"], triangles=mesh["triangles"])
    other = solve(dict(kind="overlap", frame="bench", a=compact(case["footprint"]),
                       b=compact(case["receiver"]), require_full=False,
                       flux_W_m2=case["flux_W_m2"], traction_Pa=case["traction_Pa"]))
    assert abs(other["a"]["uncovered_W"]-result["unmapped"]["power_W"]) < 1e-12
    loads = result["covered_loads"]
    if not loads:
        assert other["area_m2"] == 0
        return result
    base = dict(kind="transfer", mesh_frame="bench", **compact(case["receiver"]),
                target_normals=loads["target_normals"], max_angle_deg=.1, tolerance_m=1e-12)
    h = solve(dict(base, operation="power", **loads["heat"]))
    f = solve(dict(base, operation="force", **loads["force"]))
    for row in (h, f):
        assert not row["multiple_indices"] and not row["uncovered_indices"]
        assert row["triangle_indices"] == result["receiver_faces"]
    assert dist(h["nodal_power_W"], other["b"]["power_W"]) < 1e-12
    scale = max(hypot(*v) for v in case["traction_Pa"])  # unit square
    for a, b in zip(f["loads_N"], other["b"]["loads_N"]):
        assert dist(a, b) < 1e-12*scale
    assert dist(f["mapped_moment_Nm"], result["mapped"]["moment_Nm"]) < 1e-12*scale
    return result


if __name__ == "__main__":
    # Prescribed fields q=2x and t_z=2y-1 on a unit square.
    # The traction changes sign with y, independently of heat.
    surface = dict(square(1), triangles=[[0, 1, 2], [0, 2, 3]])
    case = dict(source="synthetic linear fields", footprint=surface,
                flux_W_m2=[0, 2, 2, 0], traction_Pa=[[0, 0, f] for f in (-1, -1, 1, 1)],
                normal_z=-1, origin_m=[0, 0, 0])
    for width in (1, .5):
        result = compare(dict(case, receiver=square(width)))
        assert result["status"] == ("full" if width == 1 else "partial")
        for key, area, power in (("mapped", width, width**2),
                                 ("unmapped", 1-width, 1-width**2)):
            row = result[key]
            assert row["power_W"] == power
            assert row["force_N"] == [0]*3
            assert dist(row["moment_Nm"], [area/6, 0, 0]) < 1e-14
            assert row["force_norm_bound_N"] >= area/2
            assert row["moment_norm_bound_Nm"] >= area/6
        assert dist(result["mapped"]["power_moment_W_m"], [2*width**3/3, width**2/2, 0]) < 1e-14
        print(width, result["mapped"], result["unmapped"])
    assert compare(dict(case, receiver=square(1, 1)))["status"] == "disjoint"

    # The receiver covers both source centroids but misses one quarter
    # of the support. Centroid-only transfer cannot detect this loss.
    receiver = square(.75)
    partial = compare(dict(case, receiver=receiver))
    points = [[2/3, 1/3, 0], [1/3, 2/3, 0]]
    common = dict(kind="transfer", mesh_frame="bench", source=case["source"],
                  points_m=points, **receiver)
    h = solve(dict(common, operation="power", power_W=[2/3, 1/3], total_W=1))
    f = solve(dict(common, operation="force", forces_N=[[0, 0, -1/6], [0, 0, 1/6]]))
    assert h["unmapped_W"] == 0 and f["unmapped_norm_sum_N"] == 0
    assert partial["unmapped"]["power_W"] == 7/16
    assert partial["unmapped"]["moment_Nm"][0] == 1/24
    print("Centroid torque", f["mapped_moment_Nm"], "covered torque", partial["mapped"]["moment_Nm"])
    # Constant tangential force at a nonzero axial lever arm.
    shifted = patch_loads(**dict(case, receiver=receiver, traction_Pa=[[2, 0, 0]]*4,
                                  origin_m=[0, .5, 1]))
    assert shifted["unmapped"]["force_N"] == [.5, 0, 0]
    assert shifted["unmapped"]["moment_Nm"] == [0, -.5, 0]
    # A grazing uncovered strip must not disappear through cancellation.
    tiny = patch_loads(**case, receiver=square(1-2**-44))
    assert tiny["status"] == "partial" and tiny["unmapped"]["power_W"] > 0
    for wrong in (dict(normal_z=1), dict(flux_W_m2=[0, 1, -1, 0])):
        try:
            patch_loads(**dict(case, receiver=receiver, **wrong))
        except ValueError:
            continue
        raise AssertionError(wrong)

    # Optical density evaluation with one square metre as a normalization
    # area. Each side has 1 W/m². Gamma is affine over the square and
    # passive at all vertices, so every two-port quadratic mean is affine.
    def optical(points):
        patches = [dict(point_m=[x, y, 0], normal=[0, 0, -1], tangent=[1, 0, 0],
                        layers=[dict(n=[2, .3], thickness_nm=20)], wavelength_nm=600,
                        angle_deg=0, polarization="s", front_W=1, rear_W=1,
                        gamma=[.4*(2*x-1), .5*(2*y-1)]) for x, y, _ in points]
        return film_loads(source="synthetic port densities per square metre", patches=patches)
    nodal = optical(surface["nodes_m"])
    q = nodal["heat"]["power_W"]
    t = nodal["force"]["forces_N"]
    assert q[1] > q[0] and abs(q[3]-q[0]) < 1e-14
    assert t[0][2]*t[3][2] < 0 and abs(t[0][2]-t[1][2]) < 1e-22
    for width in (1, .5):
        model = dict(case, source=nodal["heat"]["source"], flux_W_m2=q, traction_Pa=t,
                     receiver=square(width))
        transfer = compare(model)
        covered = transfer["covered_loads"]
        direct = optical(covered["heat"]["points_m"])
        # Re-evaluate the optical solver at new locations independently
        # and compare force-to-heat ratios without needing the cell areas.
        for f, h, g, p in zip(covered["force"]["forces_N"], covered["heat"]["power_W"],
                               direct["force"]["forces_N"], direct["heat"]["power_W"]):
            assert abs(f[2]/h-g[2]/p) < 1e-21
        ledger = transfer["mapped"]
        assert isclose(ledger["power_W"], width*q[0]+width**2*(q[1]-q[0])/2, rel_tol=1e-12)
        assert isclose(ledger["moment_Nm"][0], width*(t[3][2]-t[0][2])/12, rel_tol=1e-12)
        print("Optical footprint", width, ledger["power_W"], ledger["moment_Nm"])
