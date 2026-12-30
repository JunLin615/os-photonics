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
