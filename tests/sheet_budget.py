"""Bound angular work, compare equal-width extensions with a resolved integral."""
from os_photonics.sheet_edges import solve
from os_photonics.utilities import guide
from math import isclose,hypot,sqrt
case = dict(guide("sheet_edges")["example"],radial_nodes=10,azimuth_nodes=32,
            media_n=[1,1,1],tail_panels=4,max_angular_samples=1920)
a = solve(**case)
assert a["angular_samples"]==1920 and a["status"]=="computed"
ref = solve(**dict(case,tail_panels=1,max_angular_samples=None,radial_nodes=48))
assert isclose(a["absorbed_W"],ref["absorbed_W"],rel_tol=1e-8)
b = solve(**dict(case,tail_panels=8,evanescent_limit=sqrt((2*hypot(1,5)-1)**2-1),
                 max_angular_samples=3200))
print(a["absorbed_W"],b["absorbed_W"])
assert b["angular_samples"]==3200
for override in (dict(max_angular_samples=1919),dict(iteration=dict(cycles=3,restart=2,rtol=1e-8))):
    out = solve(**dict(case,**override))
    assert out["reason"]=="max_angular_samples" and "sheets" not in out
    print(out)
