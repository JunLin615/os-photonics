"""Two sources and a detector with an exact synthetic tail."""
from fractions import Fraction
import numpy as np
from os_photonics.readout_sign import certify, replay
from os_photonics.source_separator import verify

args = dict(training=[[1, 1]], targets=[1], tolerance=0., base=[.5, .5], limit=1.,
            transfer_K=[[1, 0]], tails_K=[[.125, .125]], reference=[1, 0],
            budget_K=.125, signed_projection_K=[1, -1], weak_K=0.)
out = certify(**args)
assert out["status"] == "excluded"
assert verify(**out["table"], weights=out["weights"],
              adjustment=out["adjustment"]) == Fraction(out["gap"])
# .25 budget plus .25 total tail touches the zero-projection candidate.
assert certify(**dict(args, budget_K=.25))["status"] == "unresolved"
test = dict(problem=out["table"], rows=1, reference=args["reference"],
            tails_K=args["tails_K"], budget_K=.25)
assert replay(**test, fractions=[2, 0]) == (1, Fraction(1, 4))
for x in ([1, 1], [-1, 2], [0, 0], [1]):
    with np.testing.assert_raises(ValueError):
        replay(**test, fractions=x)
for option in (dict(budget_K=-1.), dict(tails_K=[[-1., 1.]]), dict(reference=[1])):
    with np.testing.assert_raises(ValueError):
        certify(**dict(args, **option))
