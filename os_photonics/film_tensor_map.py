"""Tensor Bernstein deposition and shared spectrometer response."""
from itertools import product
from math import comb, fsum, prod

from .film_drift import controls
from .finite_aperture import _number


def axes(lot):
    if "axes" not in lot:
        return (lot["axis"],)
    names = lot["axes"]
    shape = lot["shape"]
    if ("axis" in lot or not names or len(set(names)) != len(names)
            or len(names) != len(shape) or any(type(n)!=int or n<2 for n in shape)
            or prod(shape) != len(lot["fields"])):
        raise ValueError("provide unique axes and a matching rectangular control net")
    return tuple(names)


def restrict(lot, spans):
    shape = lot["shape"] if "axes" in lot else [len(lot["fields"])]
    data = list(lot["fields"])
    for j,(n,span) in enumerate(zip(shape,spans)):
        stride = prod(shape[j+1:])
        for start in range(0,len(data),stride*n):
            for offset in range(stride):
                line = slice(start+offset,start+n*stride,stride)
                data[line] = controls(data[line],span)
    return data


def maps(lot, sites, spans, fine, envelope):
    # Subdivide after restriction along the first (principal) axis.
    a,b = spans[0]
    edges = [a]+[a+(b-a)*i/16 for i in range(1,16)]+[b] if fine else [a,b]
    return [envelope(lot["plan"],sites,restrict(lot,((l,h),)+spans[1:]))
            for l,h in zip(edges,edges[1:])]


def validate(surface):
    a,b = surface["range_nm"]
    rows = surface["blend"]
    if (not all(map(_number,(a,b))) or not 0<a<b or len(rows)<2 or len(rows[0])<2
            or any(len(r)!=len(rows[0]) or any(not _number(x) or not 0<=x<=1 for x in r)
                   for r in rows)):
        raise ValueError("expected positive wavelengths and rectangular blend in [0,1]")


def blend(state,row):
    t = row["time_s"]/state["duration_s"]
    if "surface" not in state:
        return t
    surface = state["surface"]
    a,b = surface["range_nm"]
    l,h = row["range_nm"]
    if not a<=l<=h<=b:
        raise ValueError("outside calibrated wavelength settings")
    x = ((l+h)/2-a)/(b-a)
    def polynomial(values,z):
        n = len(values)-1
        return fsum(comb(n,i)*z**i*(1-z)**(n-i)*v for i,v in enumerate(values))
    return polynomial([polynomial(r,x) for r in surface["blend"]],t)


def example(job):
    args = job["steps"][1]["arguments"]
    args.update(schedule=dict(start_s=1,deadline_s=55),budget=4)
    args["divisions"]["common"] = 2
    args["drift"]["surface"] = dict(range_nm=[500,650],
        blend=[[0,0],[.12,.16],[.96,1]])
    for lot in args["lots"].values():
        lot["axes"] = [lot.pop("axis"),"common"]
        lot["shape"] = [3,2]
        lot["fields"] = [{m:[v[0]+d,*v[1:]] for m,v in f.items()}
                         for f,d in product(lot["fields"],[-.00005,.00005])]
        for q in lot["candidates"]:
            q.update(time_s=48 if q["role"]=="standard" else 50, duration_s=2)
    return job
