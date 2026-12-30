"""Exact tangent, tiny denominators and an irreducible triple."""
from os_photonics.slit_fixed_gain import check
from os_photonics.complex_gain import _disk,_inside
from fractions import Fraction


def run(rows):
    return check(source="synthetic",radius=.9,readings=rows)


def row(a,b,r):
    return dict(measured=[1,0],model=[a,b],error=r)


rows = [row(.8,0,.2),row(1.2,0,.2)]
out = run(rows)
assert out["approximate_gain"]==[1,0]
point = tuple(Fraction(*pair) for pair in out["radical"])
assert all(_inside(point,_disk(r["measured"],r["model"],r["error"])) for r in rows)
rows.append(row(1,.33,.21))
assert run(rows)["conflict"]==[0,1,2]
for k in range(3):
    assert run(rows[:k]+rows[k+1:])["status"]=="compatible"
assert run([row(2.,0.,.01)])["conflict"]==[-1,0]
assert run([dict(measured=[0,0],model=[1,0],error=0)])["conflict"]==[0]
assert run([dict(measured=[1e-250,0],model=[1e-250,0],error=0)])["status"]=="compatible"
