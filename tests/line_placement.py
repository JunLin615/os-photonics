"""A sharp curvature example selects the midpoint only."""
from flint import arb_poly
from os_photonics.line_registration import placement

z = arb_poly()
opts = dict(cosine=(arb_poly([0, 1]), z), sine=(z, z), remainder_N=0, transition=".1",
            radius_rad=0, panels=16, candidates=[-1, "-.5", 0, ".5", 1], error=0,
            curvature=".5", floor_N=".0625")
r = placement(**opts)
assert r["anchors"] == ["-1", "0", "1"] and r["indices"] == [0, 2, 4]
assert placement(**dict(opts, floor_N=".25"))["indices"] == [0, 4]
assert placement(**dict(opts, floor_N=".01"))["status"] == "unresolved"
