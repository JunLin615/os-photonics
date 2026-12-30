"""Two nonnegative fractions must sum to one."""
from fractions import Fraction
import numpy as np
from os_photonics.source_margin import bracket

args = dict(training=[[1, 1]], target=[1.], tolerance=1e-9, base=[.5, .5],
            observations=np.eye(2), reference=[.75, .75])
for scale in (1., 1e-9):
    result = bracket(**dict(args, observations=scale*np.eye(2), reference=[.75*scale]*2))
    assert result["status"] == "bracketed"
    assert result["lower"] < 1/3 <= float(Fraction(result["upper"]))+1e-15
    assert abs(float(Fraction(result["upper"]))-1/3) < 1e-12
# x0 >= .75*(1-.125) moves at least .15625 each way.
result = bracket(**dict(args, observations=[[1, 0]], reference=[.75]), relative=.125)
assert result["status"] == "bracketed"
assert result["lower"] < .3125 <= float(Fraction(result["upper"])) < .312501
assert bracket(**args, relative=.01)["status"] == "unresolved"
