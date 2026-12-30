"""Signed harmonic readout. Synthetic, #1110 comment 8227125638."""
import json
import numpy as np
from scipy.special import sph_harm_y
from os_photonics.shell_meridian import grid, receiver, readout, rotate
from os_photonics.vector_shell import solve
from vector_shell import BASE, COARSE, FINE, N, R
from third_mode import MU, norm, measure, pair


def boundary(out, m, k, order):
    l = np.arange(max(abs(m), 1), order+1)
    indices = l*l+l+m-1
    _, grad = sph_harm_y(l, m, np.arccos(MU[:, None]), 0., diff_n=1)
    grad /= np.sqrt(l*(l+1))[None, :, None]
    grad[:, :, 1] /= np.sqrt(1-MU**2)[:, None]
    curl = grad[:, :, ::-1]*[-1, 1]
    a, b = [out[key][k, indices] for key in ("U_terms_nm", "V_terms_nm")]
    return np.einsum("ilc,l->ic", grad, a)+np.einsum("ilc,l->ic", curl, b)


def run(settings, rule):
    p, w = grid(R, *rule[:2])
    kernel = receiver(points_nm=p, weights_nm3=w, radius_nm=R, wavelength_nm=532, core=N,
                      cosines=MU, azimuth=rule[2], order=rule[3])
    angle = .713
    check = rotate(p[::7], 0, [angle])[0].real
    for spin in (-1, 1):
        for j in (-2, -1, 1, 2):
            def delta(x):
                z = x[..., 0]+1j*np.sign(j)*x[..., 1]
                return .006*np.maximum(0, 2*np.linalg.norm(x, axis=-1)-1)*(
                    z*np.exp(-1j*np.sign(j)*np.deg2rad(17)))**abs(j)

            out = solve(**dict(BASE, spin=spin), **settings, irradiance_W_m2=1000,
                        shell_index=lambda q: N+delta(q), expansion=3, probes_nm=np.vstack([p, check]))
            fields = out["electric_terms"]
            modes, f = readout(kernel=kernel, core=N, spin=spin, winding=j, delta_index=delta(p/R),
                               electric_terms=fields[:3, :len(p)])
            for k, m in enumerate(modes, 1):
                expected = rotate(fields[k, :len(p):7], m, [angle])[0]
                actual = fields[k, len(p):]
                error = np.linalg.norm(actual-expected)/np.linalg.norm(actual)
                ref = boundary(out, m, k, settings["order"])
                yield (spin, j, k, m), (f[k-1], ref, error)


if __name__ == "__main__":
    coarse = dict(run(COARSE, (8, 10, 19, 10)))
    for key, (f, ref, err) in run(FINE, (10, 12, 23, 12)):
        a, b, e = coarse[key]
        spin, j, k, m = key
        shift = max(norm(a-f), norm(b-ref))/norm(ref)
        for d in (.003, .006):
            scale = (d/.006)**k
            print(json.dumps(dict(spin=spin, winding=j, degree=k, mode=m, d=d,
                                  rotation=[e, err], ref_nm=pair(ref*scale),
                                  **measure(f*scale, ref*scale, shift)), allow_nan=False), flush=True)
