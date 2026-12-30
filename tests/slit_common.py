"""Exercise cancellation, index support and an archived synthetic pole exclusion."""
from os_photonics.slit_common import _bound, compare
from os_photonics.utilities import guide
from random import Random
from cmath import exp

# Each row individually satisfiable, but radius or index changes sign.
for p,q in ((1,0j),(0,1j),(0,1+2j)):
    rows = [(.1,p,q),(.1,-p,-q)]
    assert abs(_bound(rows,32)["signed_lower"]-.1)<1e-10
    assert all(_bound([r],32)["status"]=="unresolved" for r in rows)
rng = Random(771318)
for _ in range(20):
    x,u = rng.uniform(-1,1),exp(6.28j*rng.random())
    rows = []
    for i in range(16):
        p = rng.uniform(-1,1)
        q = complex(rng.uniform(-1,1),rng.uniform(-1,1))
        rows.append((x*p+(q*u).real-1e-6,p,q))
    assert _bound(rows,32)["signed_lower"]<0

case = guide("slit_pair_force")["example"]
case.update(direct=[case["direct"]],pole_error=.0001001,force_scale_per_N=1e18)
out = compare(**case)
assert out["status"]=="excluded" and out["poles"]["signed_lower"]>2e-4
assert out["family"]["status"]=="bounded"
assert compare(**dict(case,matched=False))["status"]=="unresolved"
try:
    compare(**dict(case,direct=case["direct"]*2))
except ValueError:
    pass
else:
    raise AssertionError("missed combined risk")

# One unknown complex transfer cannot explain two opposite offsets.
rows = [(.25,0,0j,("a",1j)),(.25,0,0j,("a",-1j))]
assert abs(_bound(rows,32)["signed_lower"]-.25)<1e-10
rows[-1] = (.25,0,0j,("b",-1j))
assert _bound(rows,32)["signed_lower"]<0
labels = [dict(forward="x",backward="x")]
linked = compare(**case,pole_transfer=dict(radius=.001,labels=labels))
assert not linked["force_used"] and "with_force" not in linked
assert linked["poles"]["signed_lower"]<=out["poles"]["signed_lower"]+1e-10

from os_photonics.slit_common import registration_limit
limit = registration_limit(**case,steps=6,pole_transfer=dict(radius=.001,labels=labels))
assert 0<limit["excluded_through"]<.001
assert any(h["radius"]==limit["excluded_through"] and h["signed_lower"]>0
           for h in limit["history"])
assert "with_force" not in limit and len(limit["history"])==7
