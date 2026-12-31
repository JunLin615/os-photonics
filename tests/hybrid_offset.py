"""Full parity expansion compared with a reduced sector and mirrored offsets."""
from os_photonics.hybrid_facet import solve
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
p["terms"] = 5


def shifted(x,y):
    return solve(**dict(p,polarization="both",right=dict(p["right"],center_nm=[x,y])))


aligned = shifted(0,0)["fine"]
sector = solve(**p)["fine"]
first = next(i for i,v in enumerate(aligned["ports"]) if v["side"] == "right")
assert first == 3
assert abs(complex(*aligned["S"][first][0])-complex(*sector["S"][1][0])) < 1e-10
offset = shifted(70,30)
assert offset["status"] == "unstable_port_count"
assert abs(complex(*aligned["S"][2][0])) < 1e-10
assert abs(complex(*offset["fine"]["S"][2][0])) > .01
mirror = shifted(-70,30)
for u,v in zip(offset["fine"]["drives"],mirror["fine"]["drives"]):
    for side in ("left","right"):
        for key in u[side]:
            assert abs(u[side][key]-v[side][key]) < 1e-10
try:
    solve(**dict(p,left=dict(p["left"],center_nm=[1,0])))
except ValueError as exc:
    assert "both" in str(exc)
else:
    raise AssertionError("silently dropped offset")
