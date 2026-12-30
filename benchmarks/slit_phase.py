"""Fixed-projection force inference under shared counter-beam phase bias."""
from math import radians
from cmath import exp
from os_photonics.utilities import guide
from os_photonics.slit_direction import interval
from os_photonics.slit_solve import compare
from slit_solve import fields


def challenge(bias):
    q = guide("slit_direction")["example"]
    actual = dict(q["study"],readings=[])
    pairs = []
    for row in q["study"]["readings"][::2]:
        z = complex(*row["counter"])*exp(1j*radians(bias))
        pairs.append(dict(counter=[z.real,z.imag],angle_deg=90))
    observations = list(fields(pairs,532,142.08,.001,1.5+.01j))
    for i,(row,y) in enumerate(zip(q["study"]["readings"],observations)):
        row["observed"] = [float(y.real),float(y.imag)]
        observed = dict(row,counter=pairs[i//2]["counter"])
        del observed["weight"]
        actual["readings"].append(observed)
    del actual["correlated"]
    witness = compare(study=actual)
    candidate = witness["candidate"]
    groups = {str(i):candidate["groups"][row["group"]]
              for i,row in enumerate(actual["readings"][::2])}
    ref = list(fields(pairs,532,candidate["radius_nm"],0,complex(*candidate["n"]),groups))
    discrepancy = max(abs(y-complex(*x)) for y,x in zip(ref,witness["check"]["predicted"]))
    fits = (witness["status"]=="not_excluded" and discrepancy<=1e-7
            and max(abs(y-x) for y,x in zip(ref,observations))+1e-7<=1e-4)
    for limit in ((.01,) if bias else (0,.001,.01,.1)):
        r = interval(**q,common_phase_deg=limit)
        print(bias,limit,"fit",fits,discrepancy,"phase cost",r["phase_cost"],
              "force upper",r["conditional_N"][1],"passed",fits and r["conditional_N"][1]<-1e-28,flush=True)


if __name__=="__main__":
    for bias in (0,.005,-.007):
        challenge(bias)
