"""Asymmetric quadratures, duplicate rows and cardinal phase degeneracy."""
from os_photonics.jones_affine import solve

def check(readings):
    q = dict(quantity="net_W", values=[12, 13, 8, 7], errors=[0]*4, observations=readings)
    return solve(source="synthetic", channels=[q], depth=20)

for k in range(4):
    v = [12, 13, 8, 7]
    pairs = [[j, v[(j+k)%4], 0] for j in range(4)]
    result = check(pairs)
    assert result["status"] == "compatible"
    assert result["cosine"] == str([1, 0, -1, 0][k])
    assert result["sine"] == str([0, 1, 0, -1][k])
    assert check(pairs+[[0, v[k]+1, 0]])["status"] == "incompatible"
    assert check(pairs[:-1]+[[3, pairs[-1][1]+1, 0]])["status"] == "incompatible"
assert check([[0, 13.6, .01], [1, 10.2, .01]])["cosine"] == "3/5"
