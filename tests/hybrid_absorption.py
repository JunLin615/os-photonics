"""Section-resolved loss, split and bidirectional checks."""
from os_photonics.hybrid_facet import solve, drive
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
a = dict(guide=p["left"],length_nm=500,k_core=.01)
b = dict(guide=p["right"],length_nm=200,k_core=.01)
q = solve(**p,layers=[a,b])["fine"]
split = solve(**p,layers=[dict(a,length_nm=130),dict(a,length_nm=370),b])["fine"]
reverse = solve(**dict(p,right=p["left"],left=p["right"]),layers=[b,a])["fine"]
for wave in ([[1,0],[0,0]],[[1,0],[0,1]],[[1,0],[1,0]]):
    result = drive(q,wave)
    v = result["absorbed_W"]
    w = drive(split,wave)["absorbed_W"]
    u = drive(reverse,wave[::-1])["absorbed_W"]
    assert abs(result["balance_W"]) < 1e-10
    assert min(v) > .01 and abs(v[0]-sum(w[:2])) < 1e-10 and abs(v[1]-w[2]) < 1e-10
    assert all(abs(x-y) < 1e-10 for x,y in zip(v,u[::-1]))
print(q["drives"][0])
try:
    solve(**p,layers=[dict(a,k_core=-.1)])
except ValueError:
    pass
else:
    raise AssertionError("accepted gain")
