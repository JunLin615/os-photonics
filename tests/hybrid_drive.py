"""Degenerate square and coherent two-sided junction."""
import json
from os_photonics.hybrid_facet import solve, drive
from os_photonics.utilities import guide

p = guide("hybrid_facet")["example"]
left = dict(p["left"],core_nm=[250,250])
r = solve(**dict(p,left=left,right=left,polarization="both",terms=5,scale_nm=[160,160]))
for trial in ("base","fine","wide"):
    q = r[trial]
    assert q["diagnostics"][0]["multiplicities"] == [2]
    out = drive(q,[[1,0],[0,1],[0,0],[0,0]])
    assert abs(out["balance_W"]) < 1e-10
    for a,b in zip(out["outgoing_sqrt_W"],[0,0,1,1j]):
        assert abs(complex(*a)-b) < 1e-10
q = json.loads(json.dumps(solve(**p)["fine"]))
plus,minus = [drive(q,[[1,0],[x,0]]) for x in (1,-1)]
for side in ("left","right"):
    incoherent = sum(d[side]["radiation_W"] for d in q["drives"])
    a,b = [d["radiation_W"][side] for d in (plus,minus)]
    assert abs(a-b) > .01 and abs((a+b)/2-incoherent) < 1e-12
assert abs(plus["balance_W"]) < 1e-10 and abs(minus["balance_W"]) < 1e-10
