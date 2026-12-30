"""Independent spectrometer ports. #7 comment 8230473227."""
import json
import sys
import numpy as np

from os_photonics.pupil_channel_spectrum import solve
from pupil_channel_tilt import cases, KNOTS, read, solve as calibrate


def capture(s,budget,quadratic=0):
    rng = np.random.default_rng(14320+int(np.log10(budget)))
    t,w = np.polynomial.legendre.leggauss(4)
    x = np.concatenate([(t+i)/3 for i in (-2,0,2)])
    level = budget/16
    frames = []
    for j in (0,1):
        for i,y in enumerate(KNOTS):
            mass = np.tile(w,3)*np.maximum(0,1-1.5*abs(x-float(y)))*(1+s*x+quadratic*x*x)
            for k in (1,2):
                c = mass@(x**k)/mass.sum()
                a,b,u,v = map(int,rng.poisson([level*(1+c)/2+300,level*(1-c)/2+500,3000,5000]))
                key = "spec"+str(len(frames))
                frames.append(dict(state=j,hat=i,moment=k,id=key,T=a,C=b,
                                   dark=dict(id="d"+key,T=u,C=v,duration_ratio=10)))
    return dict(source="independent polynomial splitter",kind="synthetic",risk=.005,
                knots=list(map(str,KNOTS)),gain=[.99999,1.00001],prior=[-.1,.1],
                matched_hats=True,verified_split=True,stationary=True,stable_dark=True,
                simultaneous=True,independent_poisson=True,unsaturated=True,frames=frames)


def main():
    for truth,shift,tilt,budget,base,science in cases():
        data = capture(tilt,budget)
        if "--export" in sys.argv:
            if tilt==.05 and budget==10**12:
                print(json.dumps(data))
                return
            continue
        estimate = solve(**data)
        control = solve(**capture(tilt,budget,.15))
        for name in ("prior","slope"):
            row = dict(comb=truth,tilt=tilt,budget=budget,method=name,
                       monitor=estimate["status"],control=control["status"])
            if name=="prior" or "slope" in estimate:
                slope = data["prior"] if name=="prior" else estimate["slope"]
                fit = calibrate(**base,slope=slope,shared_slope=True,panels=256)
                row.update(slope=slope,contains=slope[0]<=tilt<=slope[1],status=fit["status"])
                if fit["status"]=="outer_only":
                    error = fit["contrast_error"]
                    lo,hi = read(**science,contrast_error=error)["power_W"]
                    a,b = base["model"]["nominal_W"]
                    row.update(error=error,power_W=[lo,hi],passes=lo>0 and hi-lo<1e-4,
                               covers=lo<=a and b<=hi,encloses=error[0]<=truth*shift<=error[1])
            print(json.dumps(row),flush=True)


if __name__=="__main__":
    main()
