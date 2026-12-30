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

    # Pick two neighboring resonances. Both endpoints look deceptively
    # good when the interval between them is omitted from training.
    from os_photonics.prism import optimize_band
    modes5 = run(dict(modes,thickness_nm=5000))["result"]["modes"]
    band = sorted(degrees(asin(r["n_eff"]/1.5)) for r in modes5[-3:-1])
    thick = dict(stack,layers=[dict(n=[1.6,.001],thickness_nm=5000)])
    fit = optimize_band(thick,source="synthetic two mode angles",gap_n=1,
                        bounds_nm=[50,850],tolerance_nm=5,range_deg=band,run=run)
    first = fit["history"][0]
    assert first["upper"]>.89 and first["sample_A"]<.015
    assert first["sample_deg"]==sum(band)/2
    assert fit["status"]=="bounded" and len(fit["history"])==2
    assert abs(fit["design"]["gap_nm"]-55)<1e-7
    assert .112<fit["optimum"][0]<fit["optimum"][1]<.123
    print("Prism continuous optimum",fit["optimum"],fit["history"])

    from os_photonics.prism import exposure
    settings = dict(source="synthetic shared p monitor",ray_W=[.5e-3,.5e-3],
                    p_fraction=[.2,.2],atol_W=1e-10,run=run)
    worst = exposure(joint,**settings)
    assert worst["status"]=="bounded"
    minimum,observed = worst["minimum_W"]
    assert .63095e-3<minimum<=observed<.63097e-3
    assert worst["ray_p_W"]==[.2e-3,0.]
    assert abs(worst["witness_gap_nm"]-joint["gap_nm"]-10)<1e-9
    assert abs(worst["direct_W"]-observed)<1e-13
    assert exposure(joint,max_intervals=1,**settings)["status"]=="unresolved"
    # Independent two-direction corner check at the adverse gap.
    rows = run([dict(at(a,worst["witness_gap_nm"]),polarization=pol)
                for a in angles for pol in ("s","p")])
    s1,p1,s2,p2 = [r["result"]["A"] for r in rows]
    def corner(x):
        return (.5e-3-x)*s1+x*p1+(.3e-3+x)*s2+(.2e-3-x)*p2
    assert abs(min(corner(0),corner(.2e-3))-observed)<1e-13
    assert corner(.1e-3)-observed>5e-6
    print("Shared gap W",worst["minimum_W"],worst["ray_p_W"],corner(.1e-3))

    unequal = dict(settings,ray_W=[.75e-3,.25e-3],atol_W=1e-9)
    old = exposure(joint,**unequal)
    assert old["minimum_W"][1]<618e-6
    assert exposure(joint,max_designs=1,**unequal)["status"]=="unresolved"
    fit = exposure(joint,max_designs=255,**unequal)
    assert fit["status"]=="bounded"
    assert 653.17<fit["nominal_nm"]<653.19
    assert 644.48e-6<fit["optimum_W"][0]<=fit["optimum_W"][1]<644.485e-6
    # Hold out the continuous-law implementation. Compute both possible
    # budget vertices directly at a discrete set of actual gaps.
    gaps = [fit["nominal_nm"]+j for j in range(-10,11)]
    rows = run([dict(at(a,g),polarization=pol)
                for g in gaps for a in angles for pol in ("s","p")])
    values = [r["result"]["A"] for r in rows]
    corners = []
    for j in range(0,len(values),4):
        s,p,t,q = values[j:j+4]
        corners.append(1e-3*min(.55*s+.2*p+.25*t,.75*s+.05*t+.2*q))
    assert abs(min(corners)-fit["minimum_W"][0])<1e-9
    assert abs(corners[0]-corners[-1])<4e-9
    print("Prism redesign",fit["nominal_nm"],fit["optimum_W"],fit["designs"],min(corners))
