"""Check whether two concrete sphere models fit the same data with opposite force."""
import json
import sys
from . import solve
from .complex_gain import _pair, _real
from .slit_solve import check, _compare, _validate


def assess(*, study, candidate, layers, counter, irradiance_W_m2, force_N,
           force_error_N, force_margin_N):
    """Nominal receiver for the supplied profile, fitted settings for the uniform rival."""
    _pair(counter)
    _real(force_N)
    if _real(force_error_N)<0 or _real(force_margin_N)<0 or _real(irradiance_W_m2)<=0:
        raise ValueError("expected nonnegative force budgets and positive forward irradiance")
    rival = check(study=study,candidate=candidate)
    base = dict(task="radialsphere",wavelength_nm=study["wavelength_nm"],
                force_irradiance_W_m2=irradiance_W_m2,source=study["source"],
                steps=256,max_order=study["max_order"],force_tail=True)
    uniform = [dict(n=candidate["n"],outer_nm=candidate["radius_nm"])]
    jobs = [dict(base,layers=model,counter=dict(amplitude=counter)) for model in (layers,uniform)]
    angles = {}
    for row in study["readings"]:
        angles.setdefault(tuple(row["counter"]),[]).append(row["angle_deg"])
    jobs.extend(dict(base,layers=layers,counter=dict(amplitude=list(z)),
                     slit_half_deg=study["slit_half_deg"],slit_slope=study.get("slit_slope",0),
                  slit_phase_rad=study.get("slit_phase_rad",0),
                     angles_deg=ts) for z,ts in angles.items())
    jobs.extend(dict(base,layers=uniform,counter=dict(amplitude=list(z))) for z in angles)
    first,second,*fields = [r["result"]["standing"] for r in solve(jobs)]
    tails = [v["truncation"] for v in [first,second,*fields]]
    tail = dict(status="unresolved")
    if all(t["status"]=="bounded" for t in tails):
        force_tail = max(t["force_N"] for t in tails[:2])
        profile_tail = max(t["amplitude"] for t in tails[2:2+len(angles)])
        rival_tail = max(t["amplitude"] for t in tails[2+len(angles):])
        largest_gain = max(abs(complex(*v["gain"])) for v in candidate["groups"].values())
        amp_tail = max(profile_tail,largest_gain*rival_tail)
        tail = dict(status="bounded",force_N=force_tail,amplitude=amp_tail,
                    within=force_tail<=force_margin_N and amp_tail<=study["margin"])
    def force(data):
        f = data["longitudinal_N"]
        sign = 1 if f>force_margin_N else -1 if f< -force_margin_N else 0
        upper = abs(f-force_N)+force_margin_N
        return dict(predicted_N=f,upper_error_N=upper,within=upper<=force_error_N,sign=sign)
    left,right = force(first),force(second)
    grouped = {z:iter(f["slit"]["angular"]) for z,f in zip(angles,fields)}
    values = [next(grouped[tuple(r["counter"])])[r["channel"]] for r in study["readings"]]
    upper = max(abs(complex(*v)-complex(*r["observed"])) for v,r in zip(values,study["readings"]))
    upper += study["margin"]
    fits = (upper<=study["error"] and rival["status"]=="not_excluded"
            and left["within"] and right["within"])
    opposite = left["sign"]*right["sign"]==-1
    return dict(source=study["source"],status="opposite_witness" if fits and opposite and tail.get("within") else "unresolved",
                truncation=tail,fits=fits,opposite=opposite,profile_force=left,uniform_force=right,
                profile_predicted=values,profile_upper=upper,uniform=rival)


def seek(*, study, layers, counter, irradiance_W_m2, force_N, force_error_N,
         force_margin_N, minimum_magnitude_N, phases=32):
    """Propose a sign reversal in a local force model. Always replay both spheres."""
    _validate(study)
    _pair(counter)
    if not _real(minimum_magnitude_N)>_real(force_margin_N)>=0 or _real(force_error_N)<0:
        raise ValueError("expected positive search magnitude beyond sign margin")
    high = force_error_N-abs(float(_real(force_N)))
    if abs(force_N)<=force_margin_N or high<minimum_magnitude_N:
        return dict(status="unresolved",reason="no opposite search interval")
    n,k = study["n"]
    jobs = []
    for dr,dn,dk in ((0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
        jobs.append(dict(task="mie",wavelength_nm=study["wavelength_nm"],
                         radius_nm=study["radius_nm"]+dr*study["radius_error_nm"],
                         n=[n+dn*study["index_radius"],k+dk*study["index_radius"]],
                         max_order=study["max_order"],force_irradiance_W_m2=irradiance_W_m2,
                         counter=dict(amplitude=counter)))
    values = [r["result"]["standing"]["longitudinal_N"] for r in solve(jobs)]
    sign = -1 if force_N>0 else 1
    scale = sign/force_error_N
    grad = [(values[j]-values[j+1])*scale/2 for j in (1,3,5)]
    window = (grad,minimum_magnitude_N/force_error_N-values[0]*scale,
              high/force_error_N-values[0]*scale)
    result = _compare(study=study,phases=phases,correlated=False,linear_window=window)
    if "candidate" not in result:
        return dict(status="unresolved",reason="no proposal")
    candidate = result["candidate"]
    replay = assess(study=study,candidate=candidate,layers=layers,counter=counter,
                    irradiance_W_m2=irradiance_W_m2,force_N=force_N,
                    force_error_N=force_error_N,force_margin_N=force_margin_N)
    return dict(replay,candidate=candidate)


if __name__=="__main__":
    q = json.load(sys.stdin)
    json.dump((assess if "candidate" in q else seek)(**q),sys.stdout,allow_nan=False)
