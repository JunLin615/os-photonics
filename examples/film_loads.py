"""Synthetic film pair. Equal heat does not determine the torque."""
from math import dist, hypot, isclose
from os_photonics.film_loads import film_loads
from os_physics import solve

film = dict(layers=[dict(n=[2, .3], thickness_nm=20)], wavelength_nm=600,
            angle_deg=30, polarization="s", normal=[0, 0, -1], tangent=[1, 0, 0],
            front_W=1, rear_W=1)
mesh = dict(kind="transfer", mesh_frame="bench", max_angle_deg=.1, tolerance_m=1e-10,
            nodes_m=[[-.003, -.001, 0], [0, .002, 0], [.003, -.001, 0]],
            triangles=[[0, 1, 2]])
for phase in (1, -1, 0, .5):
    patches = [dict(film, point_m=[sign*.001, 0, 0], gamma=[0, sign*phase])
               for sign in (1, -1)]
    result = film_loads(source="synthetic opposed films", patches=patches)
    base = dict(mesh, target_normals=result["target_normals"])
    h = solve(dict(base, operation="power", **result["heat"]))
    f = solve(dict(base, operation="force", **result["force"]))
    for row in (h, f):
        assert row["covered_indices"] == [0, 1] and not row["multiple_indices"]
    assert h["triangle_indices"] == f["triangle_indices"]
    assert hypot(*h["covered_centroid_shift_m"]) < 1e-16
    assert hypot(*f["covered_moment_error_Nm"]) < 1e-23
    assert f["unmapped_norm_sum_N"] == h["unmapped_W"] == 0
    if phase == 1:
        heat = h["mapped_W"]
        torque = f["mapped_moment_Nm"][1]
        assert heat > 0 and torque < 0
    assert abs(h["mapped_W"]-heat) < 1e-12
    assert dist(h["nodal_power_W"], [heat/3]*3) < 1e-12
    assert dist(f["mapped_N"], [heat*.5/299792458, 0, 0]) < 1e-21
    assert dist(f["mapped_moment_Nm"], [0, phase*torque, 0]) < 1e-23
    print(phase, h["nodal_power_W"], f["mapped_N"], f["mapped_moment_Nm"])

# Normal incidence. Opaque n=1+2i gives R=1/2, so 2 W incident
# deposits 1 W while transferring 3 W/c toward the opposite port.
for front in (2, 0):
    patch = dict(film, layers=[dict(n=[1, 2], thickness_nm=1e6)], point_m=[0]*3,
                 angle_deg=0, front_W=front, rear_W=2-front, gamma=[0, 0])
    result = film_loads(source="opaque limit", patches=[patch])
    assert isclose(result["heat"]["total_W"], 1, rel_tol=1e-12)
    assert isclose(result["force"]["forces_N"][0][2], (front-1)*3/299792458, rel_tol=1e-12)

# A common coherence sector clipped by a total dissipation interval.
from os_photonics import session
from os_photonics.film_window import film_window

with session() as run:
    case = dict(source="synthetic heat window", patches=[dict(film, point_m=[.001, 0, 0])],
                axis=[0, 1, 0], origin_m=[0]*3, degree=[.75, 1], phase_deg=[-150, 150],
                heat_W=[.48, .52], run=run)
    report = film_window(**case)
    assert report["status"] == "computed"
    for key in ("minimum", "maximum", "nearest_zero"):
        sample = report[key]
        loads = sample["loads"]
        base = dict(mesh, target_normals=loads["target_normals"])
        h = solve(dict(base, operation="power", **loads["heat"]))
        f = solve(dict(base, operation="force", **loads["force"]))
        for row in (h, f):
            assert row["covered_indices"] == [0] and not row["multiple_indices"]
        assert h["triangle_indices"] == f["triangle_indices"]
        assert abs(h["mapped_W"]-sample["heat_W"]) < 1e-12
        assert sample["heat_violation_W"] < 1e-13
        assert abs(f["mapped_moment_Nm"][1]-sample["moment_Nm"]) < 1e-24
        print(key, sample["degree"], sample["phase_deg"], h["mapped_W"],
              f["mapped_moment_Nm"][1], sample["heat_violation_W"])

    # Two equal opposite spots with the same phase cancel exactly,
    # even though each spot individually admits a nonzero moment.
    paired = dict(case, patches=[dict(film, point_m=[x, 0, 0]) for x in (.001, -.001)],
                  heat_W=[.96, 1.04])
    pair = film_window(**paired)
    assert pair["status"] == "computed"
    assert pair["minimum"]["moment_Nm"] == pair["maximum"]["moment_Nm"] == 0
