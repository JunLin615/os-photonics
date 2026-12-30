"""Dyadic checks independent of solver tolerances."""
from fractions import Fraction
import numpy as np
from os_photonics.source_separator import separate, verify

# At the closest binary64 neighbor, a floating feasibility tolerance
# can exceed the entire separation. Replay the known separator directly.
edge = np.nextafter(1., np.inf)
assert verify(matrix=[[0, 1]], bands=[[edge, 2]], weights=[1]) == Fraction(1, 2**52)
assert verify(matrix=[[0, 1]], bands=[[1, 2]], weights=[1]) == 0
for factor in (1., 1e-15, 1e15):
    args = dict(matrix=np.eye(2)*factor, bands=np.array([[.6, .9], [.6, .9]])*factor)
    result = separate(**args)
    assert result["status"] == "excluded"
    assert verify(**args, weights=result["weights"]) == Fraction(result["gap"])
    assert separate(**dict(args, bands=np.array([[.4, .5], [.5, .6]])*factor))["status"] == "unresolved"
args = dict(matrix=[[1, 0]], bands=[[.75, 1]], base=[.5, .5])
for limit in (.25, .5, 1):
    result = separate(**args, limit=limit)
    assert (result["status"] == "excluded") == (limit < .5)
    assert verify(**args, limit=limit, weights=result["weights"],
                  adjustment=result["adjustment"]) == Fraction(result["gap"])
