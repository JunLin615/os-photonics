"""Quarter turn swaps core spans. Mirror twists give equal guided totals."""
import math
import numpy as np
from os_photonics import hybrid_facet, hybrid_bend
from os_photonics.utilities import guide

p = guide("hybrid_bend")["example"]
core = dict(p["guide"],core_nm=[300,225])
rotated = dict(core,angle_rad=math.pi/2)
swapped = dict(core,core_nm=core["core_nm"][::-1])
args = dict(left=core,scale_nm=p["scale_nm"],wavelength_nm=1550,terms=4,polarization="both")
a,b = (hybrid_facet.solve(**args,right=g)["fine"] for g in (rotated,swapped))
assert np.allclose(a["S"],b["S"],atol=1e-10,rtol=0)
p.update(guide=core,offset_nm=[0,0],slices=2,terms=4)
plus,minus = (hybrid_bend.solve(**p,twist_rad=t) for t in (.7,-.7))
assert plus["refined_parameters"]["right"]["angle_rad"]==.7
for a,b in zip(plus["refined"]["fine"]["drives"],minus["refined"]["fine"]["drives"]):
    for side in ("left","right"):
        assert abs(a[side]["guided_W"]-b[side]["guided_W"]) < 1e-10
    assert abs(a["balance_W"]) < 1e-10
print(plus["status"],plus["max_S_change"],plus["refined"]["fine"]["drives"][0])
