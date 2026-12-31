"""Lossy stack power per aperture, including outside the incident cone."""
from os_photonics.focus_loss import solve
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
case["glass_pupil"].update(radial=28,azimuth=24,na=.85,inner_na=.3)
edges = [0,.3,.85,1,1.5]
device = dict(cells=[dict(n=[1.6,.07],center_nm=[0,0,30])],pitch_nm=30)
bare = solve(**case,na_edges=edges)
out = solve(**case,na_edges=edges,**device)
ref = solve(**case,**device)
assert out["status"]==bare["status"]=="computed"
for side,key in (("rear","reflected_W"),("front","transmitted_W")):
    rows = [r for r in out["annuli"] if r["side"]==side]
    assert abs(sum(r["total_W"] for r in rows)-ref[key])<1e-13
    assert abs(sum(r["empty_W"] for r in rows)-bare[key])<1e-13
    for row in rows:
        assert abs(row["total_W"]-row["empty_W"]-row["scattered_W"]-row["interference_W"])<1e-15
        if row["na"]!=[.3,.85]:
            assert row["empty_W"]==row["interference_W"]==0
    signal = sum(r["total_W"] for r in rows if r["na"]==[1,1.5])
    print(side,signal)
    assert (signal>0 if side=="rear" else signal==0)
