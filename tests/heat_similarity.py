from fractions import Fraction as F
from os_photonics.heat_similarity import equivalent

case = dict(clock=(1, 4), lifetime=(1, 3), power=(1, 3), conductivity=(2, 4), capacity=(4, 5))
r = equivalent(**case)
assert r["ranges"]["clock"] == (F(4, 3), F(5, 2))
assert r["ranges"]["power"] == (2, 3)
for p in r["vertices"]:
    assert p["lifetime"] == p["clock"]
    assert p["power"] == p["conductivity"]
    assert p["capacity"] == p["power"]*p["clock"]
assert equivalent(**dict(case, capacity=(10, 12)))["status"] == "incompatible"
assert len(equivalent(**dict(case, capacity=(9, 9)))["vertices"]) == 1
