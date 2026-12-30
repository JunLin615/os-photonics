"""Independent angular check of the discrete radial slope. #1110 comment 8230490990."""
import json

import numpy as np
from os_photonics import session
from os_photonics.cylindrical_recoil import circular_flux
from graded_spin import geometry, index, OMEGA
from flux_gradient import trial


def angular(worker, row, transverse):
    z = row["axis"]/np.linalg.norm(row["axis"])
    x = transverse/np.linalg.norm(transverse)
    pol = np.column_stack([x, np.cross(z, x)])/np.sqrt(2)
    case = dict(geometry(row["n"]), direction=z.tolist(), polarization=pol.tolist(), rtol=1e-12)
    sphere = case["sphere"]

    def solve():
        out = worker(case)["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        return out["moments"]

    sites = solve()
    if row["model"] == "corrected":
        sphere.update(linear_correction=True, radial_correction=True,
                      harmonic_correction=True, cubic_correction=True)

    def flux(d):
        sphere["site_indices"] = [dict(ijk=s["ijk"], n=index(s["center_nm"], d)) for s in sites]
        moments = solve()
        for l in (12, 16):
            f = circular_flux(moments=moments, wavelength_nm=532, direction=z, transverse=x,
                              spin=1, counter=1j, irradiance_W_m2=1000, nodes=l, cutoff=l)
            yield np.array([f["net_W"], *f["power_W"]])

    for h in (1e-5, 5e-6):
        for plus, minus in zip(flux(row["d"]+h), flux(row["d"]-h)):
            slopes = (plus-minus)/(2*h)
            net, modes = slopes[0], slopes[1:]
            l = len(modes)//2
            m = np.arange(-l, l+1)
            side = (1-m)@modes
            yield dict(step=h, order=l, m=m.tolist(), power_W=modes.tolist(),
                       net_W=net, side_W=side, torque_Nm=(net+side)/OMEGA)


def split(worker, row, transverse):
    samples = list(angular(worker, row, transverse))
    dn, dt = row["W"]["value"][2], row["Nm"]["value"][2]
    a = max(abs(s["net_W"]-dn) for s in samples)
    b = max(abs(s["torque_Nm"]-dt) for s in samples)
    net = dn-row["W"]["reference"][2]
    side = OMEGA*dt-dn
    return dict(**row, angular=samples, net_error_W=net, mode_term_W=side,
                dominant="net" if abs(net) >= abs(side) else "modes",
                cancellation=net*side < 0, shift_W=a, shift_Nm=b,
                consistent=bool(a <= 1e-18 and b <= 1e-33))


if __name__ == "__main__":
    with session() as worker:
        for axis, transverse in [([0, 0, 1], [1, 0, 0]), ([1, 1, 1], [1, -1, 0]),
                                 ([1, 2, 3], [2, -1, 0])]:
            for n in (6, 7, 8):
                for d in (-.001, .001):
                    for row in trial(worker, axis, transverse, n, d):
                        print(json.dumps(split(worker, row, transverse), allow_nan=False), flush=True)
