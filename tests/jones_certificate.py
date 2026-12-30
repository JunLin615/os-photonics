"""Independent rational replay, with no numerical packages."""
from os_photonics.jones_certificate import verify

v = [[1, 0], [0, 1], [0, 0], [0, 0]]
case = dict(vector=v, squared_norm=2, intervals=[[1, 1]]*16, cuts=[], lower=1)
assert verify(**case)["status"] == "verified"
case["cuts"] = [dict(direction=v, weight="1/3")]
out = verify(**case)
assert out["status"] == "insufficient" and out["supported"] == "2/3"
case["cuts"][0]["weight"] = -1
try:
    verify(**case)
except ValueError:
    pass
else:
    raise AssertionError("negative cut accepted")
case.update(cuts=[], intervals=[[1, 1]]*5+[[0, 0]]+[[1, 1]]*10)
assert verify(**case)["supported"] == "0"
case["vector"][1] = [0, -1]
assert verify(**case)["supported"] == "2"
