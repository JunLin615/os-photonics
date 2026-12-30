"""Synthetic pilot calibration with an independent spatial quadrature."""
import json
import sys
import numpy as np
from os_photonics.slit_reference import calibrate


def cases():
    rng = np.random.default_rng(9031097)
    t,w = np.polynomial.legendre.leggauss(24)
    for beta,phase in ((.1,.02),(.06,-.023),(-.13,.035)):
        for N in (10**8,10**11):
            def frame(sign):
                x = (t+sign)/2
                mean = w@((1+beta*x)*np.exp(1j*phase*x))/2
                signal = .97*np.exp(.03j)*mean
                counts = []
                for ref in (2,2j,-2,-2j):
                    counts.append([int(rng.poisson(N*g*abs(signal+s*ref)**2/2+d))
                                   for s,g,d in ((1,1.04,40),(-1,.96,70))])
                return dict(reference=2,events_per_unit=N,counts=counts,saturated=False)
            q = dict(source="synthetic coherent pilot",alpha=.05/6,left=frame(-1),right=frame(1),
                     slope=[-.25,.25],phase_rad=[-.1,.1],uniform_pilot=True,linear_profile=True,
                     stationary=True,independent_poisson=True,shared_reference=True)
            yield beta,phase,N,q


if __name__=="__main__":
    for beta,phase,N,q in cases():
        if sys.argv[1:]==["--export"]:
            if N==10**11:
                print(json.dumps(q,indent=2))
                break
            continue
        r = calibrate(**q)
        a,b = r["slope"]
        lo,hi = r["phase_rad"]
        passed = (r["status"]=="bounded" and a<=beta<=b and lo<=phase<=hi and
                  lo*hi>0 and b-a<=.001 and hi-lo<=.001)
        print(beta,phase,N,r["status"],a,b,lo,hi,r["tested"],"passed",passed)
        assert calibrate(**dict(q,shared_reference=False))["status"]=="unresolved"
