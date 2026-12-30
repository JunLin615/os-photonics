"""Isotropic response, singular interior extremum, random coherent rows."""
import numpy as np
from os_photonics.combiner import allowance

for angle in (0., .04, .8, np.pi/2):
    out = allowance(scattering=np.eye(2)*.3, analyzer=[1, 0], angle_rad=angle)
    np.testing.assert_allclose(out["error"], .09*np.sin(angle), rtol=1e-12)
singular = allowance(scattering=[[1, 0], [1, 0]], analyzer=[1, 0], angle_rad=np.pi/2)
np.testing.assert_allclose(singular["angle_rad"], np.pi/4, atol=1e-14)
np.testing.assert_allclose(singular["error"], 1., rtol=1e-12)
rng = np.random.default_rng(2891)
for _ in range(20):
    S = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2))
    v = rng.normal(size=2)+1j*rng.normal(size=2)
    v /= np.linalg.norm(v)
    cap = rng.uniform(0, np.pi/2)
    out = allowance(scattering=S, analyzer=v, angle_rad=cap)
    assert abs(v.conj()@out["row"]) >= np.cos(cap)-1e-14

    def gram(row):
        y = row@S
        return np.outer(y.conj(), y)

    np.testing.assert_allclose(np.linalg.norm(gram(out["row"])-gram(v), 2),
                               out["attained"], atol=1e-13)
    for t in np.linspace(0, cap, 11):
        for a in np.arange(12)*np.pi/6:
            w = v*np.cos(t)+np.array([-v[1].conjugate(), v[0].conjugate()])*np.sin(t)*np.exp(1j*a)
            assert np.linalg.norm(gram(w)-gram(v), 2) <= out["error"]+1e-13
