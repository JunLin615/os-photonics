"""Compare two signed force predictions with shared synthetic observations."""
from slit_solve import fields,study
from radial_reference import reference, request
from os_photonics.slit_solve import compare
from os_photonics.slit_force import assess, seek


def challenge(d,search,export=False):
    pairs = [dict(counter=[0,s],angle_deg=t) for s in (1,-1) for t in range(15,166,15)]
    q = study(532,d,pairs)
    model = request(532,142.08,d)
    force = float(reference(532,142.08,d)["force"])
    shared = {str(i):"common" for i in range(len(pairs))}
    for g in (False,True):
        for a in (False,True):
            test = dict(q,gain_links=shared if g else None,offset_links=shared if a else None)
            case = dict(study=test,layers=model["layers"],counter=[0,1],
                        irradiance_W_m2=1000,force_N=force,force_error_N=3e-22,force_margin_N=1e-28)
            if search:
                out = seek(**case,minimum_magnitude_N=1e-23)
                case["candidate"] = out["candidate"]
            else:
                case["candidate"] = compare(study=test)["candidate"]
                out = assess(**case)
            independent(case,out,pairs)
            if export:
                import json
                if out["status"]!="opposite_witness":
                    raise ArithmeticError("expected first case to reproduce")
                print(json.dumps(case,indent=2))
                return
            print(d,g,a,out["status"],out["fits"],out["uniform"]["upper"],
                  out["profile_force"]["predicted_N"],out["uniform_force"]["predicted_N"],flush=True)


def independent(case,out,pairs):
    c = case["candidate"]
    mean = complex(*c["n"])
    f = reference(532,c["radius_nm"],0,mean=mean)["force"]
    target = case["force_N"]
    delta = max(abs(f-out["uniform_force"]["predicted_N"]),
                abs(target-out["profile_force"]["predicted_N"]))
    ref = list(fields(pairs,532,c["radius_nm"],0,mean,c["groups"]))
    amp = max(abs(v-complex(*w)) for v,w in zip(ref,out["uniform"]["predicted"]))
    error = max(abs(v-complex(*row["observed"])) for v,row in zip(ref,case["study"]["readings"]))
    if not (amp<=1e-7 and out["profile_upper"]<=2e-7 and delta<=1e-28):
        raise ArithmeticError("solver disagreement")
    if out["status"]=="opposite_witness" and not (
        min(abs(target),abs(f))>1e-28 and target*f<0 and abs(f-target)+1e-28<=3e-22
        and error+1e-7<=1e-4):
        raise ArithmeticError("unresolved independent witness")


if __name__=="__main__":
    import sys
    if sys.argv[1:]==["--export"]:
        challenge(.001,True,True)
    else:
        for d in (.001,-.001):
            challenge(d,sys.argv[1:]==["--seek"])
