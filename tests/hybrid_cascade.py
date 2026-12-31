"""Analytic uniform-section phase, split invariance and recoupling."""
import cmath
import math
from os_photonics.hybrid_facet import solve
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
left,step = p["left"],p["right"]
p["right"] = left


def run(*sections):
    return solve(**p,layers=[dict(guide=guide,length_nm=z) for guide,z in sections])


uniform = run((left,570))
assert uniform["reference_planes_nm"] == [0,570]
for trial in ("base","fine","wide"):
    q = uniform[trial]
    phase = math.tau*570*q["ports"][0]["n_eff"]/1550
    assert abs(complex(*q["S"][1][0])-cmath.exp(1j*phase)) < 1e-10
    assert abs(complex(*q["S"][0][0])) < 1e-10
air = dict(step,n_core=1,n_clad=1)
gap = run((air,100))["fine"]
split = run((air,30),(air,70))["fine"]
assert gap["drives"][0]["right"]["guided_W"] > .1
assert abs(complex(*gap["S"][1][0])-complex(*split["S"][1][0])) < 1e-10
print(gap["drives"][0])
forward = run((air,100),(step,200))["fine"]
backward = run((step,200),(air,100))["fine"]
for i in range(2):
    for j in range(2):
        assert abs(complex(*forward["S"][i][j])-complex(*backward["S"][1-i][1-j])) < 1e-10
