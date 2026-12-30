"""Frozen 90-degree projection with unequal port responses and reference phase bias."""
from cmath import exp
from math import radians
import numpy as np
from os_photonics.slit_counts import infer
from os_photonics.utilities import guide
from slit_solve import fields


def challenge():
    rng = np.random.default_rng(9031071)
    pairs = [dict(counter=[0,s],angle_deg=90) for s in (1,-1)]
    signals = list(fields(pairs,532,142.08,.001,1.5+.01j))
    for N in (10**11,10**12):
        q = guide("slit_counts")["example"]
        q["alpha"] = .05/4
        rows = q["study"]["readings"]
        weights = np.array([complex(*r["weight"]) for r in rows])
        truth = (weights@signals).real/abs(weights).sum()
        for row,y in zip(rows,signals):
            counts = []
            for phase in (0,90,180,270):
                ref = 2*exp(1j*radians(phase+.01))
                counts.append([int(rng.poisson(N*gain*abs(y+s*ref)**2/2+dark))
                               for s,dark,gain in ((1,40,1.04),(-1,70,.96))])
            row["frame"].update(events_per_unit=N,counts=counts)
        for labels in (["a"]*4,list("abcd"),None):
            cal = None if labels is None else dict(labels=labels,mean_gain_error=.01,reference_zero_deg=.02)
            out = infer(**q,calibration=cal)
            lo,hi = out["counts"]["projected"]
            upper = out["conditional_N"][1]
            print(N,labels,lo,truth,hi,upper,"covered",lo<=truth<=hi,"negative",upper< -1e-28)


if __name__=="__main__":
    challenge()
