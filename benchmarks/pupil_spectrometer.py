"""Synthetic calibration, issue #7 comment 8223419006."""
import argparse
from numpy.random import default_rng
from os_photonics import solve
from os_photonics.pupil_profile import enclose
from os_photonics.pupil_spectrometer import compare
from pupil_analyzer import design
from numpy.polynomial.legendre import leggauss

parser = argparse.ArgumentParser()
parser.add_argument("--photons", action="store_true", help="independent two-port efficiencies")
photons = parser.parse_args().photons
rng = default_rng(6920 if photons else 5330)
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
    frames, control = [], []
    for i,(curve,n) in enumerate(zip(responses,[100000,200000,150000,100000])):
        def band(values):
            return [[x-.002,x+.002] for x in values]
        if photons:
            left = [x*y for x,y in zip(curve,[.85,.74,.63,.52])]
            right = [(1-x)*y for x,y in zip(curve,[.51,.60,.69,.78])]
            t,c = [sum(a*b*l/532 for a,b,l in zip(mass,interpolate(side),wavelengths))/sum(mass)
                   for side in (left,right)]
            share = t/(t+c)
            calibration = dict(efficiency_T=band(left),efficiency_C=band(right),gain_ratio=[.99,1.01])
        else:
            share = sum(a*b for a,b in zip(mass,interpolate(curve)))/sum(mass)
            t,c = 1.1*share,1-share
            calibration = dict(response=band(curve),gain_ratio=[1.09,1.11])
        counts = dict(id=str(i),T=int(rng.poisson(n*t)),C=int(rng.poisson(n*c)),
                      split="fit" if i<3 else "holdout")
        frames.append(dict(counts,**calibration))
        control.append(dict(counts,response=band(curve),gain_ratio=[.99,1.01]))
    if photons:
        misuse = compare(**inputs,frames=control)
        print("Ignoring spectral efficiency",misuse["status"],misuse.get("holdout"))
    study = dict(inputs,photon_anchor_nm=532 if photons else None)
    result = compare(**study,frames=frames)
    bad = compare(**study,frames=frames[:-1]+[dict(frames[-1],T=frames[-1]["T"]+50000)])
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
            def weighted(curve):
                value = 0.
                for j,fraction in enumerate(result["joint_masses"]):
                    part = [v[j]*a for v,a in zip(basis,weights)]
                    value += fraction*sum(a*b for a,b in zip(curve,part))/sum(part)
                return value
            if photons:
                t,c = [weighted([x*l for x,l in zip(interpolate([r[k] for r in row[key]]),wavelengths)])
                       for key,k in (("efficiency_T",side),("efficiency_C",1-side))]
                bounds.append(t/(t+c))
            else:
                bounds.append(weighted(interpolate([edge[side] for edge in row["response"]])))
        lo,hi = result["observed"][row["id"]]
        assert bounds[0] <= hi+1e-12 and lo <= bounds[1]+1e-12

for n in (2,3,4):
    data = [dict(row,T=0,C=0,response=[[0,0]]*n) for row in control]
    r = compare(**dict(inputs,offsets_nm=offsets[:n]),frames=data)
    assert len(r["profile"]["mass_rays"]) == n
    assert compare(**dict(inputs,complete_support=False),frames=control)["status"]=="unresolved"
