"""Equal-reading shutter follow-up, #7 comment 8227431823."""
import json
import sys
from fractions import Fraction as F
import numpy as np
from os_photonics.pupil_registration import solve

widths = [50,100,250,500]


def frame(rng,key,k,keep):
    a,b,c,d = map(int,rng.poisson([120000*keep+3,100001,300,100]))
    return dict(id=key,probe_u=None if k is None else [0,k/1e6],count=a,reference_count=b,
                signal_dark=dict(count=c,duration_ratio=100),reference_dark=dict(count=d,duration_ratio=100),
                stable_background=True)


def direct(k,s,low):
    start = s-(0 if low else 50)
    return 1-sum(max(0,min(k,x+50)-max(0,x)) for x in (start-1000,start,start+1000))/k


def check(result,probes,bound):
    data = result["counts"]["rows"]
    def test(s,low,g=None):
        a,b = (.8,1.6) if g is None else (g,g)
        for k,row in zip([None]+probes,data):
            x,y = row["signal"]["net"]
            c,d = row["reference"]["net"]
            keep = 1 if k is None else direct(k,s,low)
            error = 0 if k is None else .005+max(k,1000-k)/k/510
            a = max(a,x/d/min(1,keep+error)) if keep+error else a
            if keep>error:
                b = min(b,y/c/(keep-error))
        return a<=b+1e-11
    for name,low in (("low",True),("high",False)):
        cells = result["cells"][name]
        for cell in cells:
            for s,z in cell["vertices"]:
                assert test(1e6*float(F(s)),low,1/float(F(z)))
        for s in np.linspace(-bound,bound,2001):
            covered = any(a-1e-14<=s/1e6<=b+1e-14 for a,b in (cell["shift_u"] for cell in cells))
            assert covered==test(s,low)


if __name__=="__main__":
    for i,name in enumerate(("low","high")):
        rng = np.random.default_rng(9801+i)
        clear = frame(rng,"clear",None,1)
        samples = [frame(rng,str(k),k,direct(k,0,i==0)) for k in widths]
        for active in [[j] for j in range(4)]+[list(range(4))]:
            for bound in (100,25,10,0):
                case = dict(source="synthetic periodic stripes",kind="synthetic",period_u=.001,
                            blocked_u=.00005,shift_u=[-bound/1e6,bound/1e6],unit_ratio=[.8,1.6],
                            frames=[clear]+[samples[j] for j in active],weight_error=1/510,
                            chromatic_error=.005,linear_poisson=True,simultaneous=True,
                            shared_ratio=True,unsaturated=True,alpha=.02)
                if "--export" in sys.argv:
                    if len(active)>1:
                        print(json.dumps(case))
                        raise SystemExit
                    continue
                report = solve(**case)
                check(report,[widths[j] for j in active],bound)
                assert name in report["compatible"]
                assert report["geometric_alias"]==(bound>=25)
                print(name,active,bound,report["compatible"],flush=True)
