"""Uniform phase, mirror symmetry, sampled S-bend and missing guided channels."""
import cmath
import math
from os_photonics.hybrid_bend import solve
from os_photonics.utilities import guide

p = guide("hybrid_bend")["example"]
r = solve(**p)
assert r["status"] == "computed" and r["max_S_change"] > 0
q = solve(**dict(p,offset_nm=[-80,0]))
for a,b in zip(r["refined"]["fine"]["drives"],q["refined"]["fine"]["drives"]):
    for side in ("left","right"):
        for field in ("guided_W","radiation_W"):
            assert abs(a[side][field]-b[side][field]) < 1e-10
    assert abs(a["balance_W"]) < 1e-10
uniform = solve(**dict(p,offset_nm=[0,0]))
trial = uniform["refined"]["fine"]
expected = cmath.exp(1j*math.tau*trial["ports"][0]["n_eff"]*p["length_nm"]/p["wavelength_nm"])
assert abs(complex(*trial["S"][2][0])-expected) < 1e-10
assert uniform["max_S_change"] < 1e-10
empty = solve(**dict(p,guide=dict(p["guide"],n_core=1.44),terms=4,slices=1))
assert empty["max_S_change"] is None and empty["status"] == "no_guided_trial"
