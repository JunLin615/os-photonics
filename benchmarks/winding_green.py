"""Independent signed radial variation of parameters. #1110 comment 8228576225."""
import json
import numpy as np
from os_photonics.winding_green import solve
from os_photonics.vector_shell import solve as boundary_solve
from shell_meridian import boundary
from third_mode import measure, norm, MU, COARSE, FINE, BASE, N


def run(settings, radial):
    for spin in (-1, 1):
        for j in (-2, -1, 1, 2):
            def delta(r, u):
                return .006*(2*r-1)*(r*np.sqrt(1-u*u))**abs(j)*np.exp(-1j*j*np.deg2rad(17))

            def profile(p):
                z = p[..., 0]+1j*np.sign(j)*p[..., 1]
                return N+.006*(2*np.linalg.norm(p, axis=-1)-1)*z**abs(j)*np.exp(-1j*j*np.deg2rad(17))

            args = dict(BASE, spin=spin)
            green = solve(**args, winding=j, order=settings["order"], radial=radial,
                          polar=settings["polar"], degrees=3, delta_index=delta, cosines=MU)
            q = green["points_nm"].reshape(-1, 3)
            out = boundary_solve(**args, **settings, shell_index=profile, expansion=3,
                                 irradiance_W_m2=1000, probes_nm=q)
            for k, m in enumerate(green["modes"], 1):
                g = green["electric_terms"][k].reshape(-1, 3)
                ref = out["electric_terms"][k]
                error = np.linalg.norm(g-ref)/np.linalg.norm(ref)
                yield (spin, j, k, m), (green["far_nm"][k-1], boundary(out, m, k, settings["order"]), error)


if __name__ == "__main__":
    coarse = dict(run(COARSE, 16))
    for key, (f, ref, err) in run(FINE, 24):
        a, b, e = coarse[key]
        spin, j, k, m = key
        shift = max(norm(a-f), norm(b-ref))/norm(ref)
        for d in (.003, .006):
            scale = (d/.006)**k
            print(json.dumps(dict(spin=spin, winding=j, degree=k, mode=m, d=d,
                                  interior=[e, err], **measure(f*scale, ref*scale, shift)),
                             allow_nan=False), flush=True)
