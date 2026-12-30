"""Group linkage, nuisance symmetry and gain-motion product."""
from os_photonics.slit_contrast import assess,design

def entry(x,v=0,r=0):
    return dict(field=[x,0],shift=[v,0],remainder=r)

rows = [dict(group="a",first=entry(1.01,.02),second=entry(1,.02)),
        dict(group="a",first=entry(.99,.02),second=entry(1,.02))]
case = dict(rows=rows,gain=.1,error=.001)
q = design(**case)
assert q["status"]=="separated" and abs(q["gap"]-.003)<1e-12
assert assess(**case,weights=q["weights"])["gap"]==q["gap"]
rows[1]["group"] = "b"
assert assess(**case,weights=q["weights"])["status"]=="unresolved"
assert design(**case)["status"]=="unresolved"
for key in ("gain","error"):
    try:
        design(**dict(case,**{key:-.001}))
    except ValueError:
        pass
    else:
        raise AssertionError("negative uncertainty accepted")
