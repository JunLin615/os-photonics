import numpy as np
from os_photonics.modal_budget import decompose


def run(a, b):
    return decompose(reference=[[1]], weights=[2], direct=[[1+1j]], reverse=[[3]],
                     first=[[a]], second=[[b]], both=[[2]], integrated=[[1]])


x = run(2, 3)
np.testing.assert_allclose(x["relative"], [np.sqrt(5), 1, 0, 1, 0])
np.testing.assert_allclose(x["signed_squared"], [1, 0, 0, 0, 0], atol=1e-15)
assert x["interaction"] == 0 and x["closure"] < 1e-15
assert np.isclose(x["gram_imag"][0][1], -1)
y = run(3, 3)
assert np.isclose(y["interaction"], 1)
assert np.isclose(y["relative"][1], .5) and np.isclose(y["relative"][2], .5)
assert np.isclose(sum(y["signed_squared"]), y["total"]**2)
assert run(3, 2)["relative"][2] == x["relative"][1]
