"""Finite patch heat and traction against analytic moments and OS Physics."""
from math import dist, fsum, isclose, hypot
from os_photonics import session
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
    nodal = result["nodal_reference"]
    assert dist(h["nodal_power_W"], nodal["nodal_power_W"]) < 1e-12
    scale = max(hypot(*v) for v in case["traction_Pa"])  # unit square
    for a, b, c in zip(f["loads_N"], other["b"]["loads_N"], nodal["loads_N"]):
        assert max(dist(a, b), dist(a, c)) < 1e-12*scale
    assert dist(f["mapped_moment_Nm"], result["mapped"]["moment_Nm"]) < 1e-12*scale
    return result


def finite_checks():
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


def guided(n, run):
    from os_photonics.film_probe import film_probe, patch_probe, projection_error
    from os_photonics.triangle_pupil import triangle_pupil
    length, alpha, young, k = 1e-4, 1.5e-8, 1e6, 100.
    area = length**2
    mesh = solve(dict(kind="mesh", frame="bench", size_m=[length]*3, shape=[n]*3))
    nodes, cells = mesh["nodes_m"], mesh["tetrahedra"]
    bath, top = mesh["node_sets"]["z+"], mesh["node_sets"]["z-"]
    triangles = mesh["faces"]["z-"]
    fixed = [3*i+j for i in range(len(nodes)) for j in (0, 1)]+[3*i+2 for i in bath]
    weights = [0.]*len(nodes)
    for face in triangles:
        for i in face:
            weights[i] += area/(6*n*n)
    structure = dict(frame="bench", nodes_m=nodes, tetrahedra=cells, material_ids=[0]*len(cells),
                     materials=[dict(E_Pa=young, nu=0, alpha_per_K=alpha)], fixed=fixed)
    model = dict(structure=structure, triangles=triangles, conductivity_W_mK=[k],
                 bath_nodes=bath, reference_K=300, observe=top, area_m2=[weights[i] for i in top],
                 wavelength_nm=633, tolerance_m=1e-12, max_angle_deg=.1, run=run)
    # Two equal-area triangles represent a single uniformly illuminated square.
    footprint = dict(frame="bench", nodes_m=[[0, 0, 0], [length, 0, 0],
                                              [length, length, 0], [0, length, 0]],
                     triangles=[[0, 1, 2], [0, 2, 3]])
    points = [[length*x/3, length*y/3, 0] for x, y in ((2, 1), (1, 2))]
    patches = [dict(point_m=p, front_W=.25, rear_W=0, gamma=[0, 0], normal=[0, 0, -1],
                    tangent=[1, 0, 0], polarization="s", angle_deg=0,
                    layers=[dict(n=[1, 2], thickness_nm=2000)], wavelength_nm=532) for p in points]
    samples = film_loads(source="synthetic uniform pump", patches=patches, run=run)
    heat, force = .25, .75/299792458  # opaque-limit independent control
    density = dict(source=samples["heat"]["source"], footprint=footprint,
                   flux_W_m2=[samples["heat"]["total_W"]/area]*4, normal_z=-1,
                   traction_Pa=[[0, 0, 2*samples["force"]["forces_N"][0][2]/area]]*4,
                   origin_m=[0, 0, 0])
    exact = patch_probe(**density, **model)
    lumped = film_probe(samples, **model)
    assert exact["status"] == "computed"
    reference = exact["mapping"]["nodal_reference"]
    # For constant density, each receiving face contributes area/3
    # to each of its vertices, regardless of source triangulation.
    for w, q, t in zip(weights, reference["nodal_power_W"], reference["loads_N"]):
        assert isclose(q, heat*w/area, rel_tol=1e-12)
        assert isclose(t[2], force*w/area, rel_tol=1e-12)

    def field(probe, key):
        return triangle_pupil(nodes_m=nodes, triangles=triangles, observe=top,
                              opd_m=probe["wavefront"][key]["opd_m"])

    for method, probe in (("area", exact["probe"]), ("points", lumped)):
        h, f = probe["power_projection"], probe["force_projection"]
        assert isclose(h["mapped_W"], heat, rel_tol=1e-12)
        for d in (0, 1):
            centroid = fsum(x[d]*w for x, w in zip(nodes, h["nodal_power_W"]))/heat
            assert abs(centroid-length/2) < 1e-16
        assert dist(f["mapped_N"], [0, 0, force]) < 1e-21
        assert dist(f["mapped_moment_Nm"], [force*length/2, -force*length/2, 0]) < 1e-25
        error = projection_error(exact["mapping"], probe)
        rms = [field(probe, key)["plane_removed_rms_m"] for key in ("heat", "force", "joint")]
        print(n, method, "projection L1 W, N", error["power_l1_W"], error["force_norm_sum_N"],
              "peak K", max(probe["temperature_K"]), "RMS OPD m", rms)
        if method == "area":
            assert error["power_l1_W"] < 1e-13 and error["force_norm_sum_N"] < 1e-21
            assert max(abs(t-300-heat*(length-x[2])/(k*area))
                       for t, x in zip(probe["temperature_K"], nodes)) < 1e-9
            pressure_opd = 2*force*length/(area*young)
            assert max(abs(v-pressure_opd) for v in probe["wavefront"]["force"]["opd_m"]) < 1e-21
            ref = pressure_opd-alpha*heat*length**2/(k*area)
            assert abs(field(probe, "joint")["piston_m"]-ref) < 1e-21
        else:
            assert error["power_l1_W"] > .01 and error["force_norm_sum_N"] > 1e-10
            assert max(probe["temperature_K"]) > 327
            assert rms[1] > 4e-12 and rms[2] > 4e-12
    if n == 2:
        missing = patch_probe(**density, **dict(model, triangles=triangles[:-1]))
        assert missing["status"] == "incomplete" and missing["probe"] is None
        assert isclose(missing["mapping"]["unmapped"]["power_W"], heat/8, rel_tol=1e-12)

    return (field(exact["probe"], "joint")["plane_removed_rms_m"],
            field(lumped, "joint")["plane_removed_rms_m"])


if __name__ == "__main__":
    finite_checks()
    with session() as run:
        coarse, point_coarse = guided(2, run)
        fine, point_fine = guided(4, run)
        assert 0 < fine < coarse < point_coarse < point_fine
