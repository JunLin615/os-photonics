"""Asymmetric synthetic source study, issue #7 comment 8223332686."""
from itertools import product
from math import cos, sin, radians
from numpy.polynomial.legendre import leggauss
from os_photonics import solve
from os_photonics.analyzer_swap import solve as observe
from os_photonics.pupil_profile import enclose
from pupil_analyzer import matrix
from pupil_roll import calibration, scan, args

profile = dict(source="synthetic relative spectral density",kind="synthetic",missing_fraction=.0002,
               knots=[[-.6,0,0],[-.1,.9,1.1],[.2,.45,.55],[.9,0,0]])
budget = dict(args["budget"], transfer_method="profile", subtiles=[2,2], profile=profile)
del budget["fwhm_nm"]
stack = args["design"]["stack"]


def nodes(n, heights):
    x,w = leggauss(n)
    offsets = [row[0] for row in profile["knots"]]
    for a,b,left,right in zip(offsets, offsets[1:], heights, heights[1:]):
        for point,weight in zip(x,w):
            t = float((point+1)/2)
            yield 532+a+t*(b-a),float(weight)*(b-a)/2*(left+t*(right-left))


def direct(q,u,n):
    x,w = leggauss(n)
    total = norm = 0.
    for wavelength, mass in nodes(n,[0,1,.5,0]):
        norm += mass
        for a,r in zip(x,w):
            for b,s in zip(x,w):
                h,k = .33+.01*a,.66+.01*b
                z = h*h+k*k
                p = (1+(q*(h*h-k*k)+2*u*h*k)/z)/2
                t = p*matrix(wavelength,1,z,"p")+(1-p)*matrix(wavelength,1,z,"s")
                total += r*s*mass*t/4
    return .95*(float(total)/norm-.04)


for pol in ("s","p"):
    lo,hi = enclose(stack=stack,profile=profile,center_nm=[532,532],angle_deg=[47.5,47.5],
                    polarization=pol,panels=1)
    for heights in product(*[sorted(set(row[1:])) for row in profile["knots"]]):
        pairs = list(nodes(12,heights))
        powers = solve([dict(stack, task="film", wavelength_nm=x, angle_deg=47.5, polarization=pol)
                        for x,_ in pairs])
        actual = sum(row["result"]["T"]*w for row,(_,w) in zip(powers,pairs))/sum(w for _,w in pairs)
        print(pol,heights,lo,actual,hi)
        assert lo <= actual <= hi


for q,u,v,angle in ((.6,-.4,.5,7),(-.5,.7,.2,-12),(.3,.2,-.7,35)):
    analyzer,_ = scan((q,u,v))
    alignment,_ = calibration(angle)
    result = observe(**dict(args,budget=budget),analyzer=analyzer,alignment=alignment)
    x,y = cos(radians(2*angle)),sin(radians(2*angle))
    coarse,fine = [direct(q*x-u*y,q*y+u*x,n) for n in (6,12)]
    low,high = result["joint"]["budget"]["shared_all"]["residual_W"]
    print(angle,coarse,fine,low,high,result["status"])
    assert low <= fine <= high
    assert result["status"] == {7:"below",-12:"above",35:"unresolved"}[angle]
