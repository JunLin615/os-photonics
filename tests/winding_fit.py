import numpy as np
from os_photonics.winding_fit import reconstruct

rng = np.random.default_rng(743)


def sample(n):
    p = rng.normal(size=(n, 3))
    return p/np.linalg.norm(p, axis=1)[:, None]*rng.uniform(.51, .99, (n, 1))


def exact(p, m):
    x, y, z = p.T
    r = np.linalg.norm(p, axis=1)

    def scalar(j):
        return (x+1j*np.sign(j)*y)**abs(j)*(1+.4j*r+z/r-r*r)

    a, b = scalar(m-1), scalar(m+1)
    return np.column_stack([a+b, 1j*(a-b), scalar(m)])


p, q = sample(80), sample(20)
for m in (-2, 0, 3):
    args = dict(radius_nm=20, mode=m, targets_nm=q*20, degree=2)
    out = reconstruct(**args, points_nm=p*20, volume_nm3=np.arange(1, 81), field=exact(p, m))
    np.testing.assert_allclose(out["field"], exact(q, m), atol=1e-13)
try:
    reconstruct(**args, points_nm=p[:4]*20, volume_nm3=[1]*4, field=exact(p[:4], m))
except ArithmeticError:
    pass
else:
    raise AssertionError("deficient rank")
