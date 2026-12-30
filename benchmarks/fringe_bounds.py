"""Continuous depth enclosures with two-stage remainders. #7 8236224746."""
from fractions import Fraction as F
import json
import numpy as np
from escape_fringes import models, grid, allocations
from strip_y import LINES
from os_photonics.return_fringes import curvature, path_error


def limits(panels):
    for w,a,p,_,eta in LINES:
        n = np.array([2.15,1.45]*8)
        delta = (550-w)*(.0001 if w < 550 else .02/350)
        yield path_error(angle_deg=a, polarization=p, wavelength_nm=w, indices=n+delta,
                         substrate_n=1.52, slope_nm_mm=1.275/np.sqrt(n*n-.5), width_mm=2.,
                         waist_mm=.3, thickness_nm=[499500,500500], panels=panels,
                         nodes=16, disk_nm=2500.)


def envelope(y, e, radius):
    weights = np.array([w*eta for w,a,p,l,eta in LINES])[:,None]
    low, high = y-e, y+e
    assert min(low.min(),high.min()) > 0
    worst, minimum = 0., 1.
    for row in allocations(radius):
        f = np.array(row,float)[:,None]
        pump = weights[0]*(f[0]*high[0,0]+(1-f[0])*high[0,1])
        signal = f[1:]*low[1:,0]+(1-f[1:])*low[1:,1]
        minimum = min(minimum,signal.mean(0).min())
        total = pump+(weights[1:]*signal).sum(0)
        worst = max(worst,(pump/total).max() if total.min() > 0 else 1.)
    return float(worst),float(minimum)


def study():
    for panels in (8,32):
        data = list(models(16,panels))
        errors = list(limits(panels))
        base = np.array([r["gauss"]+r["interpolation"] for r in errors])[:,None,None]
        bend = np.array([curvature(m) for m in data]).reshape(3,2,1)
        for step in (1.,.1,.01):
            h = np.linspace(499500,500500,round(1000/step)+1)
            y = grid(data,h)
            rem = bend*np.diff(h).max()**2/8
            for r in map(F,("0",".001",".005",".01")):
                pump_hi,signal_lo = envelope(y,base+rem,r)
                pump_lo,signal_hi = envelope(y,-base,r)
                yield dict(panels=panels, step_nm=step, errors=errors, depth_error=rem.tolist(),
                           radius=float(r), maximum_share=[pump_lo,pump_hi],
                           minimum_signal=[signal_lo,signal_hi],
                           status="within" if pump_hi <= .08 and signal_lo >= .70 else
                           "violated" if pump_lo > .08 or signal_hi < .70 else "unresolved")


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
