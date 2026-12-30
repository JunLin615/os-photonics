"""Rigid transfer of a synthetic optical wrench. #7 comment 8224987030."""
import numpy as np
from os_physics import solve as physics
from os_photonics.rigid_loads import audit, distribute
from os_photonics.vector_shell import solve

CENTER = np.array([1., -2., 3.])*1e-6
c, s = np.cos(np.deg2rad(37)), np.sin(np.deg2rad(37))
AXES = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])


def layouts():
    points = np.array([[-1, -1, 0], [1, -1, 0], [0, 2, 0]])*1e-7
    yield CENTER+points, CENTER+2*points, [[0, 1, 2]]
    skew = CENTER+np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])*1e-7
    nodes = np.vstack([p+points/5 for p in skew])
    yield skew, nodes, np.arange(len(nodes)).reshape(-1, 3).tolist()


def trial(j, d):
    def shell(p):
        return 1.5+.01j+d*(2*np.linalg.norm(p, axis=-1)-1)*((p[..., 0]+1j*p[..., 1])**j).real

    result = solve(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j, shell_index=shell,
                   counter=1j, spin=1, irradiance_W_m2=1000, order=10, radial=14,
                   polar=22, azimuth=45)
    f, t = result["force_N"], result["torque_vector_Nm"]
    for points, nodes, faces in layouts():
        out = distribute(source="synthetic rigid shell", center_m=CENTER, points_m=points,
                         force_N=f, torque_Nm=t, axes_bench=AXES)
        request = dict(kind="transfer", operation="force", mesh_frame="bench",
                       nodes_m=nodes.tolist(), tolerance_m=1e-14, triangles=faces,
                       **out["transfer"])

        def check(transfer):
            return audit(result=transfer, nodes_m=nodes, center_m=CENTER,
                         expected_force_N=AXES.T@f, expected_torque_Nm=AXES.T@t,
                         count=len(points))

        errors = check(physics(request))
        force = np.max(abs(errors["force_error_N"]))
        torque = max(np.max(abs(errors[key])) for key in ("torque_error_Nm", "origin_error_Nm"))
        print(j, d, len(points), "condition", out["condition"], "errors N Nm", force, torque)
        assert force <= 1e-31 and torque <= 1e-37
        if len(faces) > 1:
            missing = physics(dict(request, triangles=faces[:-1]))
            with np.testing.assert_raises(ValueError):
                check(missing)


if __name__ == "__main__":
    for j in (1, 3):
        for d in (-.003, .003):
            trial(j, d)
