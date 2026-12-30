"""Two achromatic equal-pilot shutters, #7 comment 8227367763."""
from functools import lru_cache
import numpy as np
from pupil_analyzer import layers,matrix
from pupil_band import sample


def scatter(wl,h,pol):
    # Air to glass. Recursively include the next interface and the
    # round trip through its incident layer. Lossless, no evanescence.
    def medium(n):
        q = np.sqrt(n*n-h)
        return q,q if pol=="s" else n*n/q
    below = medium(1.52)[1]
    r = 0
    for layer in reversed(layers):
        q,y = medium(layer["n"])
        rho = (y-below)/(y+below)
        r = (rho+r)/(1+rho*r)*np.exp(4j*np.pi*q*layer["thickness_nm"]/wl)
        below = y
    air = medium(1)[1]
    rho = (air-below)/(air+below)
    return 1-np.abs((rho+r)/(1+rho*r))**2


@lru_cache(None)
def columns(n,left):
    x,w = np.polynomial.legendre.leggauss(n)
    # In each of two u tiles reserve the blocked .00005 on one edge.
    # The same interval applies on both v tiles.
    u = np.concatenate([start+.00005*left+.000475*(x+1) for start in (.734,.735)])
    v = .001*x
    h = u[:,None]**2+v**2
    fraction = u[:,None]**2/h
    area = np.tile(w,2)[:,None]*w/8
    outputs = []
    for method in ("matrix","scatter"):
        def optics(wl,pol):
            if method=="scatter":
                return scatter(wl,h,pol)
            return np.array([[matrix(wl,1,r,pol) for r in row] for row in h])
        transmission = np.zeros((4,2))
        for i,start in enumerate((508,524,540)):
            for wl,a,b in zip(start+8*(x+1),w*(1-x)/4,w*(1+x)/4):
                s,p = (optics(wl,pol) for pol in ("s","p"))
                pair = np.array([np.sum(area*(s+(p-s)*fraction)),np.sum(area*(p+(s-p)*fraction))])
                transmission[i] += a*pair
                transmission[i+1] += b*pair
        transmission[[0,-1]] *= 2
        z,m = sample(n)
        extra = [sum(weight*np.sum(area*optics(wl,pol)) for wl,weight in zip(nodes,mass))
                 for nodes,mass in (([690],[1]),(z,m)) for pol in ("s","p")]
        outputs.append(.95*(np.r_[transmission.ravel(),extra]-.04))
    return outputs


def check(point,band,pol):
    values = []
    for left in (True,False):
        results = []
        for n in (8,12):
            for vector in columns(n,left):
                weights = np.r_[vector[:8],vector[8+2*band+int(pol=="p")]]
                results.append(point@weights)
        assert np.ptp(results)<1e-9
        values.append(results[-1])
    return values
