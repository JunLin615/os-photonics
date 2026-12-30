"""Separate slow coefficients from fast return phase. #7 8236194832."""
from fractions import Fraction as F
import json
import numpy as np
from os_photonics.return_fringes import prepare, evaluate
from os_photonics.plate_coupling import vertices
from strip_y import paths, LINES
from escape_margin import transmission


def models(nodes, panels=8):
    for w,a,p,_,eta in LINES:
        rate = 4*np.pi*np.sqrt(1.52**2-np.sin(np.deg2rad(a))**2)/w
        for f in (1.,0.):
            line = w,a,p,f,eta
            yield prepare(correlations=lambda h:paths(line,h,0.,panels,demodulate=True),
                          thickness_nm=[499500,500500],rate_rad_nm=rate,nodes=nodes)


def grid(data,h):
    return np.array([evaluate(row,h) for row in data]).reshape(3,2,-1)


def allocations(r):
    return vertices(powers=[1]*3,left_power=F(3,2),
                    left_bounds=[[0,r],[F(".5")-r,F(".5")+r],[1-r,1]])


def extremes(data,h,r):
    weights = np.array([w*eta for w,a,p,l,eta in LINES])[:,None]
    signal, pump = (np.inf,), (-np.inf,)
    for row in allocations(r):
        f = np.array(row,float)
        t = f[:,None]*data[:,0]+(1-f[:,None])*data[:,1]
        counts = weights*t
        frac = counts[0]/counts.sum(0)
        mean = (t[1]+t[2])/2
        i,j = mean.argmin(),frac.argmax()
        signal = min(signal,(mean[i],h[i],f.tolist()))
        pump = max(pump,(frac[j],h[j],f.tolist()))
    return signal,pump


def study():
    depths = [*range(499500,500501,10),499665.52734375]
    true = np.array([transmission(h,8) for h in depths]).transpose(1,2,0)
    for nodes in (8,16):
        model = list(models(nodes))
        error = abs(grid(model,depths)-true).max(axis=2)
        assert error.max() <= 1e-10
        for intervals in (1000,10000,100000):
            h = np.linspace(499500,500500,intervals+1)
            data = grid(model,h)
            for r in map(F,("0",".001",".005",".01")):
                signal,pump = extremes(data,h,r)
                yield dict(nodes=nodes, intervals=intervals, radius=float(r), residual=error.tolist(),
                           signal=signal, pump=pump, within=bool(signal[0] >= .70 and pump[0] <= .08))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
