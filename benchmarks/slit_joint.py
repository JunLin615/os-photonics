"""Joint synthetic pilot and coherent scattering with disjoint photon samples."""
import sys
import json
from slit_pilot import fields, np
from os_photonics.utilities import guide
from os_photonics.slit_reference import solve


def challenge(export):
    rng = np.random.default_rng(9031101)
    def frame(y,N,gains):
        counts = []
        for ref in (2,2j,-2,-2j):
            counts.append([int(rng.poisson(N*g*abs(y+s*ref)**2/2+d))
                           for s,g,d in zip((1,-1),gains,(40,70))])
        return dict(reference=2,events_per_unit=N,counts=counts,saturated=False)
    for beta,phase in ((.08,-.018),(-.10,.026)):
        q = guide("slit_counts")["example"]
        q["alpha"] = .05/6
        obs = fields(beta,phase)
        rows = q["study"]["readings"]
        w = np.array([complex(*row["weight"]) for row in rows])
        truth = (w@obs).real/abs(w).sum()
        for row,y in zip(rows,obs):
            row["frame"] = frame(y,10**12,(1,1))
        for N in (10**8,10**11):
            pilot = guide("slit_reference")["example"]
            for key,s in (("left",-1),("right",1)):
                t,weight = np.polynomial.legendre.leggauss(24)
                x = (t+s)/2
                y = .97*np.exp(.03j)*(weight@((1+beta*x)*np.exp(1j*phase*x)))/2
                pilot[key] = frame(y,N,(1.04,.96))
            case = dict(pilot=pilot,receiver=q,alpha=.05,matched=True,center_calibrated=True)
            if export:
                if N==10**11:
                    print(json.dumps(case,indent=2))
                    return
                continue
            result = solve(**case)
            a,b = result["calibration"]["slope"]
            l,h = result["calibration"]["phase_rad"]
            low,high = result["receiver"]["counts"]["projected"]
            upper = result["receiver"]["conditional_N"][1]
            covers = a<=beta<=b and l<=phase<=h and low<=truth<=high
            print(beta,phase,N,a,b,l,h,covers,upper,"pass",covers and upper< -1e-28)
            assert solve(**dict(case,center_calibrated=False))["status"]=="unresolved"


if __name__=="__main__":
    challenge(sys.argv[1:]==["--export"])
