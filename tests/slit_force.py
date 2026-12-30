"""Installed replay. Verify that a bad fit, ambiguous sign or absent tail cannot pass."""
from os_photonics.utilities import guide
from os_photonics.slit_force import assess

q = guide("slit_force")["example"]
r = assess(**q)
assert r["status"]=="opposite_witness" and r["truncation"]["within"]
assert r["profile_force"]["sign"]==-1 and r["uniform_force"]["sign"]==1
assert len(r["uniform"]["predicted"])==44
assert r["uniform"]["upper"]<6e-5
for change in (dict(force_error_N=1e-22),dict(force_margin_N=1e-23),
               dict(study=dict(q["study"],error=5e-5)),
               dict(study=dict(q["study"],max_order=4))):
    trial = assess(**dict(q,**change))
    assert trial["status"]=="unresolved"
assert not trial["truncation"].get("within")
