"""Equal-power polarization identity and exact hard-error propagation."""
import numpy as np
from os_photonics.jones_probe import states, recover

q = states(squared_norm=2)
np.testing.assert_allclose(np.sum(abs(q)**2, axis=1), 2)
a = np.arange(16).reshape(4, 4)*(1+2j)
matrix = a+a.conj().T
readings = [np.vdot(v, matrix@v).real for v in q]
result = recover(squared_norm=2, readings=readings, errors=[1e-12]*16)
assert np.linalg.norm(result["matrix"]-matrix, ord=2) <= result["operator_error"]
exact = recover(squared_norm=2, readings=[2]*16, errors=[0]*16)
np.testing.assert_array_equal(exact["matrix"], np.eye(4))
assert exact["operator_error"] == 0
for errors in ([0]*15, [-1]*16, [np.inf]*16):
    with np.testing.assert_raises(ValueError):
        recover(squared_norm=2, readings=readings, errors=errors)

for ratio in (0, .25, .5, .875):
    repeat = [ratio, 2*ratio+32, 0]
    out = recover(squared_norm=2, readings=[34]*16, errors=[0]*16, repeat=repeat)
    assert out["bias_interval"] == ["32", "32"]
    assert out["operator_error"] == 0
    np.testing.assert_array_equal(out["matrix"], np.eye(4))
for repeat in ([1, 3, 0], [-1, 3, 0], [.25, 3, -1]):
    with np.testing.assert_raises(ValueError):
        recover(squared_norm=2, readings=[34]*16, errors=[0]*16, repeat=repeat)
