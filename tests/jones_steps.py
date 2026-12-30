"""Shared coefficients versus independent frame fits and known rational phases."""
from fractions import Fraction
from os_photonics.jones_steps import solve
from os_photonics.utilities import guide

q = guide("jones_steps")["example"]
out = solve(**q)
assert out["status"] == "compatible" and out["sine"] == "1"
base, = q["channels"]
bad = [[0, 11.1, 0], [2, 9.2, 0]]


def check(*rows):
    return solve(**dict(q, channels=rows))


assert check(dict(base, observations=bad))["status"] == "incompatible"
for item, sine in zip(bad, ("1", "4/5")):
    assert check(dict(base, observations=[item]))["sine"] == sine

# Lock sin(phi)=4/5. The two readings can use separate calibrations
# at exactly this phase, but their difference would require B=111.25.
phase_lock = dict(quantity="axial_N", values=[5, 0, -5, 0], errors=[0]*4,
                  observations=[[1, -4, 0]])
pair = dict(base, values=[1000, 1100, 1000, 900], errors=[10]*4,
            observations=[[0, 1089, 0], [2, 911, 0]])
for item in pair["observations"]:
    assert check(phase_lock, dict(pair, observations=[item]))["sine"] == "4/5"
assert check(phase_lock, pair)["status"] == "incompatible"

for x in (-3, 3):
    for y in (-4, 4):
        force = dict(quantity="axial_N", values=[5, 0, -5, 0], errors=[0]*4,
                     observations=[[0, x, 0], [1, -y, 0]])
        torque = dict(quantity="torque_Nm", values=[8, 13, 8, 3], errors=[0]*4,
                      observations=[[2, 8-y, 0], [3, 8-x, 0]])
        out = check(force, torque)
        assert Fraction(out["cosine"]) == Fraction(x, 5)
        assert Fraction(out["sine"]) == Fraction(y, 5)
        assert check(force, dict(torque, observations=[[2, 8+y, 0]]))["status"] == "incompatible"

assert check(dict(base, observations=[[0,10,0], [0,11,0]]))["status"] == "incompatible"
for obs in ([], [[4, 1, 0]], [[1, 1, -1]], [[False, 1, 0]]):
    try:
        check(dict(base, observations=obs))
    except ValueError:
        continue
    raise AssertionError(obs)
