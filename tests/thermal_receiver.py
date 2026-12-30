"""Constant transverse mode, reciprocity and separated-depth truncation."""
import numpy as np
from os_photonics.thermal_receiver import response

full = [0., 2.]
a = [[.1, .3], [.5, .8], [0., .4]]
b = [[.2, 1.], [.3, .7], [1., 1.9]]
args = dict(length_m=2., conductivity_W_mK=3., sources_m=[a, [full, full, [.1, .2]]],
            receivers_m=[b, [full, full, [1., 2.]]])
out = response(**args, order=48)
ref = out["response_K_W"]
np.testing.assert_allclose(ref[:, 1], .15/12, rtol=1e-13)
np.testing.assert_allclose(ref[1, 0], .2/12, rtol=1e-13)
reverse = response(**dict(args, receivers_m=args["sources_m"], sources_m=args["receivers_m"]),
                   order=48)
np.testing.assert_allclose(reverse["response_K_W"].T, ref, rtol=1e-13)
for n in (1, 4, 12):
    trial = response(**args, order=n)
    assert np.all(abs(trial["response_K_W"]-ref) <= trial["tail_K_W"])
for change in (dict(receivers_m=[a]), dict(length_m=1.), dict(order=0),
               dict(sources_m=[[full, full, [0, 0]]])):
    try:
        response(**{**args, "order": 8, **change})
    except ValueError:
        continue
    raise AssertionError(change)
