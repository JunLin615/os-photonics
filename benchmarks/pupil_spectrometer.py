"""Synthetic calibration, issue #7 comment 8223419006."""
from numpy.random import default_rng
from os_photonics import solve
from os_photonics.pupil_profile import enclose
from os_photonics.pupil_spectrometer import compare
from pupil_analyzer import design
from numpy.polynomial.legendre import leggauss

rng = default_rng(5330)
offsets = [-.6,-.1,.2,.9]
responses = [[.95,.05,.05,.05],[.05,.95,.05,.05],[.05,.05,.95,.05],[.2,.9,.4,.7]]
inputs = dict(source="synthetic linear filter",kind="synthetic",alpha=.05,simultaneous=True,
              independent_dark_free=True,unsaturated=True,fixed_shape=True,complete_support=True,
              offsets_nm=offsets)
wavelengths, weights, basis = [], [], []
x,w = leggauss(12)
for i,(a,b) in enumerate(zip(offsets,offsets[1:])):
    for z,r in zip(x,w):
        t = (1+float(z))/2
        wavelengths.append(532+a+t*(b-a))
        weights.append(float(r)*(b-a)/2)
        basis.append([1-t if i==j else t if i+1==j else 0. for j in range(4)])
table = solve([dict(design["stack"],task="film",angle_deg=47.5,wavelength_nm=v,
                    polarization="p") for v in wavelengths])


def interpolate(values):
    return [sum(a*b for a,b in zip(v,values)) for v in basis]


for heights in ([0,1,.5,0],[.2,.1,1,.4],[1,0,0,0]):
    mass = [a*b for a,b in zip(weights,interpolate(heights))]
    frames = []
    for i,(curve,n) in enumerate(zip(responses,[100000,200000,150000,100000])):
        share = sum(a*b for a,b in zip(mass,interpolate(curve)))/sum(mass)
        frames.append(dict(id=str(i),T=int(rng.poisson(n*1.1*share)),C=int(rng.poisson(n*(1-share))),
                           response=[[x-.002,x+.002] for x in curve],gain_ratio=[1.09,1.11],
                           split="fit" if i<3 else "holdout"))
    result = compare(**inputs,frames=frames)
    bad = compare(**inputs,frames=frames[:-1]+[dict(frames[-1],T=frames[-1]["T"]+50000)])
    predicted = result["holdout"][0]["share"]
    avg = sum(a*row["result"]["T"] for a,row in zip(mass,table))/sum(mass)
    band = enclose(stack=design["stack"],polarization="p",angle_deg=[47.5,47.5],
                   center_nm=[532,532],panels=1,profile=result["profile"])
    print(heights,share,predicted,avg,band,result["status"],bad["status"])
    assert bad["profile"] == result["profile"]
    assert bad["holdout"][0]["share"] == predicted
    assert result["status"] == "not_excluded" and bad["status"]=="holdout_mismatch"
    assert predicted[0] <= share <= predicted[1] and predicted[1]-predicted[0] <= .05
    assert band[0] <= avg <= band[1] and band[1]-band[0] <= .001
    for row in frames:
        bounds = []
        for side in (0,1):
            curve = interpolate([edge[side] for edge in row["response"]])
            value = 0.
            for j,fraction in enumerate(result["joint_masses"]):
                part = [v[j]*a for v,a in zip(basis,weights)]
                value += fraction*sum(a*b for a,b in zip(curve,part))/sum(part)
            bounds.append(value)
        lo,hi = result["observed"][row["id"]]
        assert bounds[0] <= hi+1e-12 and lo <= bounds[1]+1e-12

for n in (2,3,4):
    data = [dict(row,T=0,C=0,response=[[0,0]]*n) for row in frames]
    r = compare(**dict(inputs,offsets_nm=offsets[:n]),frames=data)
    assert len(r["profile"]["mass_rays"]) == n
    assert compare(**dict(inputs,complete_support=False),frames=frames)["status"]=="unresolved"
