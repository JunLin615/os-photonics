"""Synthetic split pilot and independent phase-ramp counterexample."""
import json
import sys
from radial_reference import reference, np
from os_photonics.utilities import guide
from os_photonics.slit_pilot import solve


def fields(beta,phase):
    x,w = np.polynomial.legendre.leggauss(24)
    weight = w*(1+beta*x)*np.exp(1j*phase*x)/2
    readings = []
    for z in (1j,-1j):
        f = reference(532,142.08,.001,counter=z,angles_deg=90+.5*x)
        readings.extend(weight@f["amplitude"])
    return np.array(readings)


def challenge(export=False):
    rng = np.random.default_rng(9031091)
    for beta in (.1,-.08):
        q = guide("slit_counts")["example"]
        q["alpha"] = .05/6
        rows = q["study"]["readings"]
        w = np.array([complex(*row["weight"]) for row in rows])
        values = fields(beta,0)
        truth = (w@values).real/abs(w).sum()
        for row,value in zip(rows,values):
            counts = []
            for ref in (2,2j,-2,-2j):
                counts.append([int(rng.poisson(1e12*abs(value+s*ref)**2/2+dark))
                               for s,dark in ((1,40),(-1,70))])
            row["frame"]["counts"] = counts
        left,right = 1-beta+beta**2/3,1+beta+beta**2/3
        for N in (10**4,10**6):
            def sample(a,b,scale):
                return [int(rng.poisson(1.2*a*scale+40)),int(rng.poisson(.9*b*scale+70))]
            pilot = dict(source="synthetic uniform pilot",alpha=.05/6,
                         direct=sample(left,right,N),swapped=sample(right,left,.8*N),
                         dark=[int(rng.poisson(400)),int(rng.poisson(700))],
                         dark_duration_ratio=10,power_response=[.9998,1.0002],
                         simultaneous=True,common_beam_ratio=True,stable_detectors=True,
                         unsaturated=True,poisson=True,independent_log=True)
            case = dict(pilot=pilot,receiver=q,alpha=.05,matched=True,
                        flat_phase=True,uniform_pilot=True,linear_amplitude=True)
            if export:
                if N==10**6:
                    print(json.dumps(case,indent=2))
                    return
                continue
            report = solve(**case)
            lo,hi = report["calibration"]["slope"]
            a,b = report["receiver"]["counts"]["projected"]
            upper = report["receiver"]["conditional_N"][1]
            print(beta,N,lo,hi,upper,"covered",lo<=beta<=hi,a<=truth<=b,
                  "passed",lo<=beta<=hi and a<=truth<=b and upper< -1e-28,flush=True)
        print("identical pilot powers, opposite phase ramps",
              max(abs(fields(beta,.02)-fields(beta,-.02))),flush=True)


if __name__=="__main__":
    challenge(sys.argv[1:]==["--export"])
