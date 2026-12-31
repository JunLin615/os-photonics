"""Synthetic external E and H vs continuum integration of cubewave moments."""
import itertools
import numpy as np

from os_photonics import solve, open3d


def unpack(v):
    a = np.array(v)
    return a[..., 0]+1j*a[..., 1]


def continuum(model, targets):
    # Integrate each uniform polarization cube with product Gauss quadrature.
    source = solve(dict(task="cubewave", **model))["result"]
    k = 2*np.pi/model["wavelength_nm"]
    x, w = np.polynomial.legendre.leggauss(5)
    sample = np.array(list(itertools.product(x, repeat=3)))*model["pitch_nm"]/2
    weight = np.prod(list(itertools.product(w/2, repeat=3)), axis=1)
    result = np.zeros((2, len(targets), 3), complex)
    for cell in source["moments"]:
        p = unpack(cell["moment_nm3"])
        r = targets[:, None]-cell["center_nm"]-sample
        dist = np.linalg.norm(r, axis=2, keepdims=True)
        u = r/dist
        phase = np.exp(1j*k*dist)/dist
        radial = u*(u@p)[..., None]
        e = phase*(k*k*(p-radial)+(3*radial-p)*(1/dist**2-1j*k/dist))
        zh = phase*(k*k+1j*k/dist)*np.cross(u, p)
        result += np.einsum("abcd,c->abd", [e, zh], weight)
    return result


previous = np.inf
for m in (1, 3):
    pitch = 40/m
    cells = [dict(ijk=list(p), n=[1.15, .02])
             for p in itertools.product(range(-(m//2), m//2+1), repeat=3)]
    probes = [[m, m, 2*m], [2*m, -m, m], [0, 0, -2*m]]
    obj = dict(wavelength_nm=532, pitch_nm=pitch, cells=cells)
    response = open3d.solve(**obj, source="synthetic cube", probes=probes, nodes=16*m)
    recv = response["fine"]["receiver"]
    np.testing.assert_allclose(recv["incident"]["flux"], [[0,0,np.cos(response["phase_step_rad"][2]/2)]]*3,
                               atol=1e-12)
    for key in ("E", "Z0H"):
        np.testing.assert_allclose(unpack(recv["total"][key]),
                                   unpack(recv["incident"][key])+unpack(recv["scattered"][key]))
    reference = continuum(obj, np.array(probes)*pitch)
    observed = np.array([unpack(recv["scattered"][k]) for k in ("E", "Z0H")])
    error = np.linalg.norm(reference-observed)/np.linalg.norm(reference)
    print(m, error, response["receiver_change"], response["status"])
    assert error < previous
    previous = error
assert previous < .1

for invalid in ([], [[0,0,0]], [[0,0,50]], [[1.1,3,1]]):
    try:
        open3d.solve(**obj, source="synthetic cube", probes=invalid, nodes=8)
    except ValueError:
        continue
    raise AssertionError(invalid)
