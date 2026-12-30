"""State composition, delayed channels and activation at a snapshot."""
import numpy as np
from os_photonics.cooling_points import solve
from os_photonics.utilities import guide

case = guide("cooling_points")["example"]
tracking = dict(tau_s=5e-9, initial_K=[1e-8, 2e-8], activation_s=4e-9)
first, middle, last = solve(**case, tracking=tracking)["gates"]
assert first["rise_K"] == tracking["initial_K"] and first["tail_K"] == [0., 0.]
restart = dict(tracking, initial_K=middle["rise_K"], activation_s=17e-9)
again = solve(**dict(case, gates=case["gates"][2:]), tracking=restart)["gates"][0]
np.testing.assert_allclose(again["rise_K"], last["rise_K"], atol=1e-20, rtol=0)
for bad in [dict(activation_s=5e-9), dict(tau_s=-1), dict(initial_K=[0.])]:
    with np.testing.assert_raises(ValueError):
        solve(**case, tracking=dict(tracking, **bad))
with np.testing.assert_raises(ValueError):
    solve(**case, tracking=tracking, reset_tau_s=1.)
