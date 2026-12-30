"""Independent Cartesian check of roll and contrast with synthetic Jones powers."""
from itertools import combinations
from math import cos, hypot, radians, sin, sqrt
from random import Random

from os_photonics.analyzer_axis import compare


def sample(rand):
    # Independently calculate intensities for an incoherent mixture of
    # orthogonal linear Jones inputs viewed through an ideal analyzer.
    roll,offset = rand.uniform(-10,10),rand.uniform(-90,90)
    k = rand.uniform(.25,.9)
    rows,edges = [],[]
    for i in range(5):
        a,b = rand.uniform(-90,90),rand.uniform(-90,90)
        x,y = radians(a+offset),radians(b+roll)
        parallel = cos(x)*cos(y)+sin(x)*sin(y)
        crossed = -cos(x)*sin(y)+sin(x)*cos(y)
        power = ((1+k)*parallel**2+(1-k)*crossed**2)/2
        share = [power-.017,power+.017]
        rows.append(dict(analyzer_deg=a,reference_deg=b,share=share,
                         split="fit" if i<4 else "holdout"))
        u,v = cos(radians(2*(a-b))),-sin(radians(2*(a-b)))
        if i<4:
            edges.extend([(u,v,2*share[1]-1),(-u,-v,1-2*share[0])])
    limits = [.2,.95]
    out = compare(source="synthetic Jones mixture",contrast=limits,
                  readings=rows,reference_roll_deg=[-10,10])
    assert out["status"]=="not_excluded"
    assert any(lo<=offset<=hi for lo,hi in out["absolute_deg"])

    # In Cartesian modulation coordinates intersect the annulus with all
    # half planes. Linear extrema occur at corners or smooth circle tangencies.
    points = []
    for r in limits:
        points.extend([(u*r,v*r),(-u*r,-v*r)])
        for p,q,t in edges:
            if abs(t)<=r:
                d = sqrt(r*r-t*t)
                points.extend([(t*p-d*q,t*q+d*p),(t*p+d*q,t*q-d*p)])
    for (p,q,t),(a,b,h) in combinations(edges,2):
        det = p*b-q*a
        if abs(det)>1e-12:
            points.append(((t*b-h*q)/det,(h*p-t*a)/det))
    # Minimum radius may occur on an open segment or at the origin.
    points.extend((p*t,q*t) for p,q,t in edges)
    points.append((0,0))
    feasible = [(x,y) for x,y in points if limits[0]-1e-11<=hypot(x,y)<=limits[1]+1e-11
                and all(a*x+b*y<=c+1e-11 for a,b,c in edges)]
    for values,bounds in [([(1+u*x+v*y)/2 for x,y in feasible],out["holdout"][0]["share_hull"]),
                          ([hypot(x,y) for x,y in feasible],out["contrast_hull"])]:
        assert abs(min(values)-bounds[0])<1e-9 and abs(max(values)-bounds[1])<1e-9


if __name__=="__main__":
    random = Random(996)
    for _ in range(20):
        sample(random)
    print("20 Jones mixtures, 80 Cartesian extrema agree within 1e-9")
