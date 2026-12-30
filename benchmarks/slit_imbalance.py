"""Shared complex imbalance changes the observations and the axial force."""
from cmath import exp
from math import radians
from radial_reference import reference
from os_photonics.utilities import guide
from os_photonics.slit_direction import interval
from os_photonics.slit_solve import compare
from slit_solve import fields


def challenge(a,phi):
    q = guide("slit_direction")["example"]
    pairs = []
    for s in (1,-1):
        z = 1j*s*(1+a)*exp(1j*radians(phi))
        pairs.append(dict(counter=[z.real,z.imag],angle_deg=90))
    readings = list(fields(pairs,532,142.08,.001,1.5+.01j))
    actual = dict(q["study"],readings=[])
    del actual["correlated"]
    for i,(row,y) in enumerate(zip(q["study"]["readings"],readings)):
        row["observed"] = [float(y.real),float(y.imag)]
        item = dict(row,counter=pairs[i//2]["counter"])
        del item["weight"]
        actual["readings"].append(item)
    fit = compare(study=actual)
    c = fit["candidate"]
    groups = {str(i):c["groups"][row["group"]] for i,row in enumerate(actual["readings"][::2])}
    n = complex(*c["n"])
    ref = list(fields(pairs,532,c["radius_nm"],0,n,groups))
    delta = max(abs(y-complex(*x)) for y,x in zip(ref,fit["check"]["predicted"]))
    ok = (fit["status"]=="not_excluded" and delta<=1e-7 and
          max(abs(x-y) for x,y in zip(ref,readings))+1e-7<=1e-4)
    def force(z):
        return reference(532,c["radius_nm"],0,mean=n,counter=z)["force"]
    z = complex(*pairs[0]["counter"])
    f = force(z)
    identity = (1-abs(z)**2)*force(0)+z.imag*force(1j)
    print("actual",a,phi,"fit",ok,"amplitude difference",delta,"force identity",abs(f-identity),flush=True)
    if not abs(f-identity)<=1e-28:
        raise ArithmeticError("force mismatch")
    for limit in ((1e-4,) if a else (1e-5,1e-4,1e-3)):
        for phase in ((.01,) if phi else (0,.01)):
            result = interval(**q,common_amplitude_error=limit,common_phase_deg=phase)
            lo,hi = result["conditional_N"]
            if ok and not lo<=f<=hi:
                raise ArithmeticError("candidate escaped")
            print(limit,phase,hi,"passed",ok and hi< -1e-28,flush=True)


if __name__=="__main__":
    challenge(0,0)
    challenge(-3e-5,.005)
