"""Factorial receiver calibration challenge, synthetic and single-wavelength."""
from slit_solve import study, fields
from os_photonics.slit_solve import compare


def challenge(wave):
    pairs = [dict(counter=[0,s],angle_deg=t) for s in (1,-1) for t in range(15,166,15)]
    q = study(wave,.001,pairs)
    shared = {str(i):"common" for i in range(len(pairs))}
    for g in (False,True):
        for a in (False,True):
            test = dict(q,gain_links=shared if g else None,offset_links=shared if a else None)
            r = compare(study=test)
            c = r["candidate"]
            ref = list(fields(pairs,wave,c["radius_nm"],0,complex(*c["n"]),c["groups"]))
            delta = max(abs(y-complex(*x)) for y,x in zip(ref,r["check"]["predicted"]))
            residual = max(abs(y-complex(*x["observed"])) for y,x in zip(ref,q["readings"]))
            if not delta<=1e-7 or (r["status"]=="not_excluded" and residual+1e-7>1e-4):
                raise ArithmeticError("independent candidate unresolved")
            print(wave,g,a,r["status"],r["projection"]["lower"],r["check"]["upper"],delta,flush=True)


if __name__=="__main__":
    for wave in (430,450,455,460):
        challenge(wave)
