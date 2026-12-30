"""Run after installation. Shared calibration and boundary controls."""
from os_photonics.complex_gain import compare


def row(x, y, radius, split="fit", prediction=(1,0)):
    return dict(split=split, predicted=prediction, observed=[x,y], error=radius)


def check(*items):
    return compare(source="synthetic", gain_center=[0,0], gain_error=2,
                   readings=list(items))


a = row(0, 0, 1)
b = row(2, 0, 1, "holdout")
assert check(a,b)["joint_gain"] == [1,0]
assert check(a, row(2.0000000000000004,0,1,"holdout"))["status"] == "holdout_mismatch"
assert check(row(0,1,0,prediction=(0,1)), b)["joint_gain"] == [1,0]
assert check(row(0,1,0,prediction=(0,0)), b)["status"] == "fit_mismatch"
assert check(row(0,1,1,prediction=(0,0)), b)["status"] == "not_excluded"
assert check(a,b,row(-2,0,1,"holdout"))["status"] == "holdout_mismatch"
# Pairwise overlap without a common point.
r = check(row(-.9,0,1), row(.9,0,1), row(0,1.55,1,"holdout"))
assert r["status"] == "holdout_mismatch"
assert check(row(-.9,0,1), row(.9,0,1), row(0,1.4,1,"holdout"))["joint_gain"]
r = check(row(1,0,0), row(-1,0,0), b)
assert r["independent_fit"] and r["status"] == "fit_mismatch"

from os_photonics.slit_gain import search

slit = dict(half_width_deg=1, cosine=dict(S1=[[0,0],[1,0]]))
channel = dict(angle_deg=90,channel="S1",observed=[.01,0],error=.001)
q = dict(slit=slit,gain_center=[1,0],gain_error=0,channels=[channel])
assert search(**q,offset_deg=[-2,2],budget=1)["status"] == "unresolved"
assert search(**q,offset_deg=[-2,2])["status"] == "not_excluded"
assert search(**q,offset_deg=[-.1,.1])["status"] == "excluded"

from os_photonics.slit_gain import mirrored_floor

# Constant real amplitude 1. Direct readings 1,2 with matching mirrored
# quadratures require at least .5 error for any common complex gain.
for key, sign in (("S1",-1),("S2",1)):
    pairs = [dict(angle_deg=45*i, direct=[i,0], mirror=[0,sign*i]) for i in (1,2)]
    model = dict(half_width_deg=.5, cosine={key:[[1,0],[0,0]]})
    assert mirrored_floor(slit=model, channel=key, pairs=pairs,
                          offset_limit_deg=1, gain_cap=2) == .5
    rows = [dict(angle_deg=45,channel=key,observed=[1,0],error=.01),
            dict(angle_deg=45,channel=key,observed=[0,sign],error=.01,
                 slit=dict(model,cosine={key:[[0,sign],[0,0]]}))]
    assert search(slit=model,channels=rows,gain_center=[1,0],gain_error=.1,
                  offset_deg=[-1,1])["status"] == "not_excluded"
