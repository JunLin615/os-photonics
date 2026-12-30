"""Flat response with an analytic allocation threshold."""
from fractions import Fraction as F
import numpy as np
from os_photonics.plate_budget import budget


def flat(v):
    return dict(rate=1., loop=np.array([0.]), mass=np.array([v]))


args = dict(pairs=[(flat(1),flat(0)),(flat(.5),flat(.5))], powers=[1,1],
            nominal=[0,1], thickness_nm=[1,2], panels=2, ceiling=.5, steps=16)
r = budget(**args)
assert F(r["safe"]["radius"]) == F(1,2)
assert F(r["violation"]["radius"]) == F(1,2)+F(1,65536)
assert budget(**dict(args,ceiling=.8))["status"] == "all_within"
assert budget(**dict(args,nominal=[1,0]))["status"] == "nominal_excluded"
