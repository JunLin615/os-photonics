"""Synthetic discrete, continuum and read-only Physics check. #7 comment 8229106760."""
import json
import numpy as np
from os_photonics.green_heat import sample
from os_photonics.thermal_modes import project
from shell_heat import R, N, BATH, L, K, physics, deposit, point_heat

MODES = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 0, 0], [0, 0, 2]]
BOX = dict(origin_m=[-L/2]*3, lengths_m=[L]*3, conductivity_W_mK=K, modes=MODES)


def optical(pair, weights, i):
    def harmonic(j, weight):
        return lambda r, u: (.003*weight*np.exp(-1j*j*np.deg2rad(17))*(2*r-1)
                             *(r*np.sqrt(1-u*u))**abs(j))
    harmonics = {j: harmonic(j, weight) for j, weight in zip(pair, weights)}
    return sample(radius_nm=R, wavelength_nm=532, spin=1, counter=1j, core=N,
                  irradiance_W_m2=1000, harmonics=harmonics, degrees=4, order=10+2*i,
                  radial=16+4*i, polar=22+4*i, azimuth=45+8*i)


def observe(volume):
    return project(**BOX, points_m=volume["points_m"], power_W=volume["power_W"])["projection_K"]


def transfer(volume, n):
    grid = deposit(points_m=volume["points_m"], power_W=volume["power_W"], shape=[n]*3,
                   spacing_m=[L/n]*3, origin_m=BOX["origin_m"])
    grid.update(k_W_mK=K, faces={"z-": dict(temperature_K=BATH)})
    out = physics(dict(kind="thermal", grid=grid))
    p, centers = np.asarray(out["power_W"]), np.asarray(out["grid"]["centers_m"])
    centroid = np.linalg.norm(p@centers/p.sum()-volume["centroid_m"])
    gap = p.sum()-volume["total_W"]
    if abs(gap) > 1e-22 or centroid > 1e-18:
        raise ArithmeticError("power or first moment lost")
    mapped = project(**BOX, points_m=centers, power_W=p)["projection_K"]
    fv = project(**BOX, points_m=centers, power_W=p, shape=[n]*3)
    actual = (np.array(out["temperature_K"])-BATH)@fv["basis"]/len(p)
    return mapped, fv["projection_K"], actual, centroid, gap


def trial(pair, weights):
    solutions = [optical(pair, weights, i) for i in (0, 1)]
    for axis, frame in (("z", np.eye(3)), ("x", np.eye(3)[[2, 0, 1]])):
        a, b = [point_heat(out, source="synthetic", axes_bench=frame) for out in solutions]
        low, ref = observe(a), observe(b)
        lumped = project(**BOX, points_m=[b["centroid_m"]], power_W=[b["total_W"]])["projection_K"]
        for n in (4, 8, 12):
            mapped, fv, actual, center, gap = transfer(b, n)
            for j, mode in enumerate(MODES):
                scale = abs(ref[j])
                valid = scale > 1e-12 and abs(low[j]-ref[j]) <= .0001*scale
                errors = dict(mapping=mapped[j]-ref[j], solver=actual[j]-mapped[j],
                              total=actual[j]-ref[j], lumped=lumped[j]-ref[j],
                              discrete=actual[j]-fv[j])
                yield dict(pair=pair, weights=[[z.real, z.imag] for z in weights], axis=axis, n=n,
                           mode=mode, resolved=bool(valid), reference_K=ref[j], mapped_K=mapped[j],
                           physics_K=actual[j], fv_K=fv[j], errors_K=errors, optical_K=low[j]-ref[j],
                           centroid_m=center, gap_W=gap,
                           passed={k: bool(valid and abs(v) <= .01*scale) for k, v in errors.items()})


if __name__ == "__main__":
    for pair in ((-1, 0, 1), (-2, 1, 2)):
        for weights in ((1, .25j, .7), (.5-.5j, 1+.3j, .6)):
            for row in trial(pair, weights):
                print(json.dumps(row, allow_nan=False), flush=True)
