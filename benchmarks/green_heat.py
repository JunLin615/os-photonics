"""Spatial heat comparison on common quadrature. #1110 comment 8229051653."""
import json
import numpy as np
from os_photonics.green_heat import sample
from os_photonics.green_stress import series, radiation
from os_photonics.vector_shell import solve, surface_stress
from os_photonics.shell_heat import point_heat
from vector_shell import BASE, N


def trial(pair, weights):
    def harmonic(j, weight):
        return lambda r, u: (.003*weight*np.exp(-1j*j*np.deg2rad(17))*(2*r-1)
                             *(r*np.sqrt(1-u*u))**abs(j))

    def profile(p):
        z = p[..., 0]+1j*p[..., 1]
        return N+.003*(2*np.linalg.norm(p, axis=-1)-1)*sum(
            c*(z if j >= 0 else z.conj())**abs(j)*np.exp(-1j*j*np.deg2rad(17))
            for j, c in zip(pair, weights))

    harmonics = {j: harmonic(j, weight) for j, weight in zip(pair, weights)}
    heat, centroids, metrics = [], [], []
    for i, order in enumerate((10, 12)):
        grid = dict(**BASE, order=order, radial=16+4*i, polar=22+4*i, irradiance_W_m2=1000)
        azimuth = 45+8*i
        args = dict(**grid, degrees=4, harmonics=harmonics)
        green = sample(**args, azimuth=azimuth)
        ref = solve(**grid, azimuth=azimuth, shell_index=profile, samples=True)
        load = surface_stress(radiation=radiation(expansion=series(**args), degree=4)["radiation"],
                              surface_nm=300, polar=24+4*i, azimuth=49+8*i, energy=True)
        transfers = [point_heat(row, source="synthetic") for row in (green, ref)]
        heat.append([row["total_W"] for row in transfers])
        centroids.append([row["centroid_m"]*1e9 for row in transfers])
        a, b = green["samples"], ref["samples"]
        np.testing.assert_allclose(a["points_nm"], b["points_nm"], atol=1e-12)
        np.testing.assert_allclose(a["weights_nm3"], b["weights_nm3"], rtol=1e-12)
        errors = []
        for ids in np.split(np.arange(len(a["electric"])), 2):
            w = b["weights_nm3"][ids]
            def norm(f):
                return np.sqrt(w@np.sum(abs(f[ids])**2, axis=1))
            rel = norm(a["electric"]-b["electric"])/norm(b["electric"])
            p, q = [v["power_W"][ids] for v in transfers]
            errors.append([rel, abs(p-q).sum()/q.sum()])
        metrics.append(dict(errors=errors, surface=abs(load["net_W"]-green["heat_W"]),
                            heat=abs(heat[-1][0]-heat[-1][1]),
                            center=np.linalg.norm(centroids[-1][0]-centroids[-1][1])))
    shift = max(abs(np.diff(heat, axis=0)[0]))
    move = max(np.linalg.norm(np.diff(centroids, axis=0)[0], axis=1))
    ok = shift <= 1e-18 and move <= .001 and all(
        np.max(v["errors"]) <= .01 and max(v["surface"], v["heat"]) <= 3e-17
        and v["center"] <= .01 for v in metrics)
    yield dict(pair=pair, weights=[[z.real, z.imag] for z in weights], metrics=metrics,
               heat_W=heat, centroids_nm=np.asarray(centroids).tolist(), shift_W=shift,
               shift_nm=move, passed=bool(ok))
if __name__ == "__main__":
    for pair in ((1, -1), (1, -2), (1, 0), (-1, 0, 1), (-2, 1, 2)):
        options = (((1, .1j), (.5-.5j, 1+.3j), (1.6, .6), (0, 1)) if len(pair) == 2
                   else ((1, .25j, .7), (.5-.5j, 1+.3j, .6)))
        for weights in options:
            for row in trial(pair, weights):
                print(json.dumps(row, allow_nan=False), flush=True)
