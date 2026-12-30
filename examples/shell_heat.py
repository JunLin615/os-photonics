"""Synthetic 3D volume to Physics. See #7 comment 8224847367."""
import numpy as np
from os_physics import solve as physics
from os_photonics.vector_shell import solve
from os_photonics.shell_heat import point_heat, deposit

R = 142.08
L = 4*R*1e-9
N = 1.5+.01j
K = 1.
BATH = 300.


def optical(j, order, radial, polar, azimuth):
    def material(p):
        g = ((p[..., 0]+1j*p[..., 1])**j).real
        return N+.003*(2*np.linalg.norm(p, axis=-1)-1)*g

    return solve(radius_nm=R, wavelength_nm=532, core=N, shell_index=material,
                 counter=1j, spin=1, irradiance_W_m2=1000, order=order,
                 radial=radial, polar=polar, azimuth=azimuth, samples=True)


def mean(points, powers):
    z = points[:, 2]+L/2
    return powers@(L*z-z*z/2)/(K*L**3)


def transfer(volume, n):
    points, power = volume["points_m"], volume["power_W"]
    step = L/n
    grid = deposit(points_m=points, power_W=power, shape=[n]*3,
                   spacing_m=[step]*3, origin_m=[-L/2]*3)
    grid.update(k_W_mK=K, faces={"z-": dict(temperature_K=BATH)})
    out = physics(dict(kind="thermal", grid=grid))
    p = np.array(out["power_W"])
    centers = np.array(out["grid"]["centers_m"])
    centroid_error = np.linalg.norm(p@centers/p.sum()-volume["centroid_m"])
    if abs(p.sum()-volume["total_W"]) > 1e-22 or centroid_error > 1e-18:
        raise ArithmeticError("power or first moment lost")
    source = mean(points, power)
    shifted = mean(centers, p)
    thermal = np.mean(np.array(out["temperature_K"])-BATH)
    errors = np.array([shifted-source, thermal-shifted, thermal-source])/source
    print("cells", n, "relative map, thermal, total", errors, "pass", abs(errors) <= .01,
          "sink gap W", sum(out["environment_W"])-p.sum(), "centroid shift m", centroid_error)


if __name__ == "__main__":
    for j in (1, 3):
        estimates = [optical(j, *grid) for grid in ((8, 10, 16, 33), (10, 14, 22, 45))]
        for z, axes in [("z", np.eye(3)), ("x", np.eye(3)[[2, 0, 1]])]:
            volumes = [point_heat(out, source="synthetic volume", axes_bench=axes)
                       for out in estimates]
            a, b = [mean(v["points_m"], v["power_W"]) for v in volumes]
            if not abs(a/b-1) <= .0001:
                raise ArithmeticError("optical refinement unresolved")
            for v, out in zip(volumes, estimates):
                if not abs(v["total_W"]-out["heat_W"]) <= 1e-22:
                    raise ArithmeticError("optical heat mismatch")
            print("j", j, "cold axis", z, "reference rise K", b, "optical change", a/b-1)
            for n in (4, 8, 12):
                transfer(volumes[1], n)
