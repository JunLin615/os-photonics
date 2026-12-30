"""Post-hoc local search at a fixed reverse amplitude change of −0.0001."""

from scipy.optimize import minimize
from scipy.special import spherical_jn, spherical_yn
import numpy as np
import json
from os_photonics.utilities import guide

study = guide("slit_direction")["example"]["study"]
n0 = complex(*study["n"])
rn = study["index_radius"]
y = np.array([complex(*r["observed"]) for r in study["readings"]])
k = 2 * np.pi / 532
l = np.arange(1, 13)
L = l * (l + 1)
phase = (-1.0) ** (l + 1)
norm = (2 * l + 1) / L
z = np.array([1j, 1j, -1j, -1j]) * 0.9999
nodes, w = np.polynomial.legendre.leggauss(16)


def solve(x):
    r = 142.08 + 0.02 * x[0]
    n = n0 + rn * (x[1] + 1j * x[2])
    u = r * k
    v = n * u
    j = spherical_jn(l, u)
    dj = spherical_jn(l, u, True)
    h = j + 1j * spherical_yn(l, u)
    dh = dj + 1j * spherical_yn(l, u, True)
    f = (1 + v * spherical_jn(l, v, True) / spherical_jn(l, v)) / np.array([n * n, 1])[:, None] - 1
    a, b = (f * j - u * dj) / (f * h - u * dh)
    A = (1 + phase * z[:, None]) * a
    B = (1 - phase * z[:, None]) * b
    mu = np.cos(np.deg2rad(90 + 0.1 * x[3] + x[8:, None] * 2e-5 + 0.5 * nodes))
    prev, p = 0, 1
    s = np.zeros_like(mu, dtype=complex)
    for i in range(12):
        j = i + 1
        t = j * mu * p - (j + 1) * prev
        first = A[:, i, None] * p + B[:, i, None] * t
        second = B[:, i, None] * p + A[:, i, None] * t
        s[::2] += norm[i] * first[::2]
        s[1::2] += norm[i] * second[1::2]
        prev, p = p, ((2 * j + 1) * mu * p - (j + 1) * prev) / j
    gains = 1 + 0.001 * (x[4:8:2] + 1j * x[5:8:2])
    values = s @ (w / 2) * np.repeat(gains, 2)
    A, B = A[0], B[0]
    ext = np.sum((2 * l + 1) * ((A + B) - phase * z[0].conjugate() * (A - B)) / 2)
    m = (l * (l + 2) / (l + 1))[:-1] @ (A[:-1] * A[1:].conj() + B[:-1] * B[1:].conj()) + norm @ (
        A * B.conj()
    )
    force = 4 * np.pi / k**2 * (ext - m).real * 1e-15 / 299792458
    return force, values


x = np.array(
    [
        (142.07581701625588 - 142.08) / 0.02,
        0.0001380822472075 / rn,
        0.000027225020754649 / rn,
        0.011310031410780082,
        -0.434266240919,
        -0.300046473283,
        -0.429776497323,
        -0.33221847351,
        0,
        0,
        0,
        0,
    ]
)
proposals = []
for allow in [False, True]:

    def limits(t):
        _, p = solve(t)
        return np.r_[
            1 - 1e-9 - t[1:3] @ t[1:3],
            1 - 1e-9 - t[4:6] @ t[4:6],
            1 - 1e-9 - t[6:8] @ t[6:8],
            1e4 * (1e-4 - 1.01e-7 + allow * (2e-6 + 1e-6 * abs(p)) - abs(p - y)),
        ]

    out = minimize(
        lambda t: -solve(t)[0] * 1e22,
        x,
        method="SLSQP",
        bounds=[(-0.99999999, 0.99999999)] * 8 + ([(-1, 1)] * 4 if allow else [(0, 0)] * 4),
        constraints=dict(type="ineq", fun=limits),
        options={"ftol": 1e-11, "maxiter": 200},
    )
    if not out.success:
        raise ArithmeticError(out.message)
    t = out.x
    proposals.append(
        dict(
            radius_nm=str(float(142.08 + 0.02 * t[0])),
            n=[str(float(n0.real + rn * t[1])), str(float(n0.imag + rn * t[2]))],
            gains={
                group: [str(float(1 + 0.001 * t[j])), str(float(0.001 * t[j + 1]))]
                for group, j in (("5", 4), ("16", 6))
            },
            offset_deg=str(float(0.1 * t[3])),
            differential_offsets_deg=[str(float(v * 2e-5)) for v in t[8:]],
        )
    )
print(json.dumps(proposals, indent=2))
