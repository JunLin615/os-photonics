"""Matched-film phase gauge and finite detectors on both sides."""
from math import isclose
from os_photonics.aperture_return import solve
from os_photonics.utilities import guide

case = guide("aperture_return")["example"]
def receiver(z, sign):
    return [dict(frame=dict(origin_nm=[0,0,z], u=[1,0,0], v=[0,sign,0]),
                 shape=[1,1], dx_nm=100, dy_nm=100, subcells=3,
                 detector=dict(shape=[1,1], pitch_nm=[100,100], center_nm=[0,0],
                               samples_per_axis=2))]

case["receivers"] = dict(transmitted=receiver(3000,1), reflected=receiver(0,-1))
def power(out, side):
    assert out["status"] == "converged"
    return out["receivers"][side]["steps"][-1]["detector"]["active_W"]

case["plane"]["n"] = 1.3
s = case["screens"][0]
s.update(r=[0,0],t=[1,0])
bare = solve(**case)
del s["r"],s["t"]
s["coating"] = dict(source="synthetic matched medium", angle_deg=30,
                    layers=[dict(n=1.3,thickness_nm=113)])
matched = solve(**case)
for side in case["receivers"]:
    assert power(bare,side)>0
    assert isclose(power(matched,side),power(bare,side),rel_tol=1e-12)
    for k in ("ex","ey"):
        for row,ref in zip(matched[side]["plane"][k],bare[side]["plane"][k]):
            for a,b in zip(row,ref):
                assert abs(complex(*a)-complex(*b)) < 1e-12
s["coating"].update(source="synthetic absorber", layers=[dict(n=[2,.2],thickness_nm=65),
                                                       dict(n=1.6,thickness_nm=20)])
coated = solve(**case)
assert coated["films"][0]["s"]["S"] != coated["films"][0]["p"]["S"]
assert power(coated,"transmitted") < power(matched,"transmitted")
print([power(coated,side) for side in ("reflected","transmitted")])
