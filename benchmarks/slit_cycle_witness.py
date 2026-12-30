"""Replay feasibility of the frozen four-channel phase cycle."""
import json
import sys
from slit_cycle import BEAM,COMMANDS,fields,np,reference,_json,guide
from slit_counter_witness import nodes
from os_photonics.slit_samples import propose


def trial(optics,linked,export,return_fields=False):
    m,y,_,_ = fields(optics,.001,48)
    target = y/m[0]
    study = guide("slit_direction")["example"]["study"]
    del study["correlated"]
    links = {str(i):"common" for i in range(4)}
    study.update(gain_links=links if linked else None,offset_links=links,readings=[
        dict(counter=_json(z*BEAM),angle_deg=t,group=str(i),channel="S1",observed=_json(target[i]))
        for i,(z,t) in enumerate(COMMANDS)])
    x,w = nodes(optics,32)
    case = dict(study=study,force_counter=_json(1j*BEAM),irradiance_W_m2=1000,phases=64,
                force_window_N=None if linked else [1e-24,1e-21],
                samples=[dict(x=float(t),weight=_json(v)) for t,v in zip(x,w)])
    if export:
        print(json.dumps(case))
        return
    proposal = propose(**case)
    if "candidate" not in proposal:
        print(proposal)
        return
    c = proposal["candidate"]
    result = proposal["replay"]
    x,w = nodes(optics,48)
    actual = []
    for i,(z,t) in enumerate(COMMANDS):
        g = c["groups"][str(i)]
        ref = reference(532,c["radius_nm"],0,mean=complex(*c["n"]),counter=z*BEAM,
                        order=14,angles_deg=t+g["offset_deg"]+.5*x)
        actual.append(complex(*g["gain"])*(w@ref["amplitude"][:,0])/sum(w))
    force = reference(532,c["radius_nm"],0,mean=complex(*c["n"]),counter=1j*BEAM,order=14)["force"]
    delta = max(abs(v-complex(*p)) for v,p in zip(actual,result["predicted"]))
    gap = abs(force-result["force_N"])
    residual = max(abs(actual-target))+study["margin"]
    sign = -1 if linked else 1
    ok = (delta<1e-8 and gap<1e-28 and min(sign*force,sign*result["force_N"])>1e-28
          and max(residual,result["upper"])<=study["error"])
    if return_fields:
        if not ok:
            raise ArithmeticError("witness did not replay")
        return np.array(actual)
    print(optics[0],linked,c,force,"window",proposal["in_window"],"errors",result["errors"],
          "upper",residual,"delta",delta,gap,"witness",bool(ok))


if __name__=="__main__":
    for profile in ((-.11,-.028,.093,-.047,-.023),(.094,.021,-.097,.039,.017)):
        if "--export" in sys.argv:
            trial(profile,True,True)
            break
        for linked in (True,False):
            trial(profile,linked,False)
