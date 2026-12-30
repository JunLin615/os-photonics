"""Synthetic four-step photon counts, fixed receiver projection and family risk."""
import json
import sys
from math import radians
from cmath import exp
import numpy as np
from os_photonics.slit_counts import infer
from os_photonics.utilities import guide
from slit_solve import fields


def challenge(bias,seed,export=False):
    rng = np.random.default_rng(seed)
    pairs = []
    for s in (1,-1):
        z = 1j*s*exp(1j*radians(bias))
        pairs.append(dict(counter=[z.real,z.imag],angle_deg=90))
    signals = list(fields(pairs,532,142.08,.001,1.5+.01j))
    for N in (10**9,10**11,10**12):
        q = guide("slit_direction")["example"]
        q.update(alpha=.05/3,stationary=True,independent_poisson=True,common_phase_deg=.01 if bias else 0)
        rows = q["study"]["readings"]
        weights = np.array([complex(*r["weight"]) for r in rows])
        truth = (weights@signals).real/abs(weights).sum()
        for row,y in zip(rows,signals):
            del row["observed"]
            counts = []
            for ref in (2,2j,-2,-2j):
                counts.append([int(rng.poisson(N*abs(y+s*ref)**2/2+dark))
                               for s,dark in ((1,40),(-1,70))])
            row["frame"] = dict(reference=2,events_per_unit=N,counts=counts,saturated=False)
        if export:
            if N==10**12:
                print(json.dumps(q,indent=2))
            continue
        out = infer(**q)
        lo,hi = out["counts"]["projected"]
        covered = bool(lo<=truth<=hi)
        upper = out["conditional_N"][1]
        print(bias,N,"radius",out["counts"]["radius"],"covered",covered,
              "force upper",upper,"passed",covered and upper< -1e-28,flush=True)


if __name__=="__main__":
    export = sys.argv[1:]==["--export"]
    challenge(0,9031065,export)
    if not export:
        challenge(.005,9031066)
