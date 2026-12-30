"""Optical prism and lossy guide, synthetic 600 nm example."""
from math import asin, degrees, atan, pi, sqrt
from os_photonics import session
from os_photonics.prism import optimize

d = 328.9436791166706
modes = dict(task="modes",wavelength_nm=600,n_core=1.6,n_clad=1,thickness_nm=d,
             polarization="TE")
stack = dict(wavelength_nm=600,incident_n=1.5,substrate_n=1,polarization="s",
             layers=[dict(n=[1.6,.0001],thickness_nm=d)])
with session() as run:
    p = run(modes)["result"]["modes"][1]["n_eff"]
    q = sqrt(1.6**2-p*p)
    assert abs(2*pi*d*q/600-pi-2*atan(sqrt(p*p-1)/q))<1e-10
    angle = degrees(asin(p/1.5))
    args = dict(source="synthetic prism coupler",gap_n=1.,bounds_nm=[450.,850.],run=run)
    single = optimize(stack,angles_deg=[angle],**args)
    angles = [angle,angle-.01]
    joint = optimize(stack,angles_deg=angles,tolerance_nm=10.,**args)
    assert single["status"]==joint["status"]=="sampled"
    assert 692.63<single["gap_nm"]<692.64 and 633.11<joint["gap_nm"]<633.13
    assert .7684<joint["worst_bracket"][0]<.7685
    assert abs(min(v["A"] for v in joint["checks"])-joint["worst_bracket"][0])<1e-10

    def at(a,h):
        return dict(stack,task="film",angle_deg=a,layers=[
            dict(n=1,thickness_nm=h),*stack["layers"]])
    gaps = [single["gap_nm"],joint["gap_nm"]-10,joint["gap_nm"]+10]
    out = run([at(a,h) for a in [angle-.01,angle-.005,angle+.005] for h in gaps])
    loss = [row["result"]["A"] for row in out]
    assert loss[0]<.55 and min(loss[4:6])>.93 and max(loss[7:])<.54
    assert all(r["result"]["T"]==0 for r in out)
    # p sees a different loaded guide. Test the bounded solution only.
    p_case = optimize(dict(stack,polarization="p"),angles_deg=angles,tolerance_nm=10.,**args)
    assert p_case["status"]=="sampled" and p_case["worst_bracket"][0]<.001
    print("Prism",angle,single["gap_nm"],joint["gap_nm"],joint["worst_bracket"],
          "holdouts",loss[4:6],loss[7:])

    from os_photonics.prism import verify
    narrow = verify(joint,range_deg=[angle-.01,angle],minimum=.76,run=run)
    wide = verify(joint,range_deg=[angle-.01,angle+.005],minimum=.76,run=run)
    assert narrow["status"]=="bounded" and wide["status"]=="violation"
    print("Prism full range",[(v["gap_nm"],v["evaluations"],
          max(i["max"] for i in v["intervals"])) for v in narrow["checks"]])
