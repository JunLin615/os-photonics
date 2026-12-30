"""Exact minimum-movement thermal ambiguity. #7 registration 8230720184."""
import json
from itertools import product
import numpy as np
from os_photonics.thermal_modes import project
from os_photonics.thermal_slab import observe

R = 142.08e-9
L = 4*R
P = 1e-12
TRAIN = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0], [2, 0, 0], [0, 0, 2]]
MODES = TRAIN+[[1, 2, 1], [2, 1, 1]]


def twins():
    sites = np.array(list(product((-1, 1), (-2, -1, 1, 2), (-1, 1))))
    points = sites*(R/4)
    width = R/8
    x, y, z = sites.T
    # All densities below are expressed as fractions of P in units of 1/32.
    target = 2+z
    change = (z > 0)*x*np.where(abs(y) == 1, 1, -1)
    rows = []
    for sign in (0, -1, 1):
        shares = target+sign*change
        if min(shares) < 0 or shares.sum() != 32 or abs(shares-2).sum() != 16:
            raise ArithmeticError("invalid power or movement")
        p = shares*P/32
        modes = project(points_m=points, power_W=p, widths_m=[width]*3, origin_m=[-L/2]*3,
                        lengths_m=[L]*3, conductivity_W_mK=1., modes=MODES)
        layers = observe(depth_m=points[:, 2]+L/2, power_W=p, widths_m=width,
                         height_m=L, area_m2=L**2, conductivity_W_mK=1.,
                         slabs_m=L*np.array([[.30, .44], [.56, .70]]))["rise_K"]
        observations = np.r_[modes["projection_K"][-2:], layers[0]-layers[1]]
        training = np.r_[p.sum()/P, (p/P)@sites/4, modes["source_W"][:-2]/P]
        rows.append(dict(sign=sign, shares_32=shares.tolist(), training=training.tolist(),
                         held_K=observations.tolist()))
    # Independent parity-reduced prediction for the positive 121 witness.
    pi = np.pi
    delta = (np.cos(pi/8)-np.cos(pi/4))*np.sin(pi/16)*np.sin(27*pi/32)/8
    for q in (1, 2, 1.5):
        angle = q*pi/64
        delta *= np.sin(angle)/angle
    expected = delta*P/(L*pi**2*7.25)
    held = np.array([row["held_K"] for row in rows])
    for row in rows[1:]:
        np.testing.assert_allclose(row["training"], rows[0]["training"], atol=1e-12, rtol=0)
        np.testing.assert_allclose(row["held_K"][1:], held[0, 1:], atol=1e-20, rtol=0)
    if not held[1, 0] < -1e-12 < 1e-12 < held[2, 0]:
        raise ArithmeticError("expected opposite resolved signs")
    np.testing.assert_allclose(held[:, 0], [0., -expected, expected], atol=1e-20, rtol=0)
    return dict(expected_121_K=expected, radius_m=R, total_W=P, points_m=points.tolist(), width_m=width,
                modes=MODES, minimum_l1=.5, rows=rows)


if __name__ == "__main__":
    print(json.dumps(twins(), allow_nan=False))
