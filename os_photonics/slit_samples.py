"""Replay a concrete sphere and complex aperture quadrature via direct Mie fields."""
import json
import sys
from math import fsum,isfinite
from . import solve
from .complex_gain import _pair,_real
from .slit_solve import _validate_candidate,_validate,_proposal,_json
from .slit_direction import _force,_coefficients,_field


def check(*,study,candidate,samples,force_counter,irradiance_W_m2):
    """Samples contain normalized coordinates x and unnormalized integration weights."""
    _validate_candidate(study,candidate)
    weights,total = _weights(study,samples,force_counter,irradiance_W_m2)
    base = dict(task="mie",wavelength_nm=study["wavelength_nm"],radius_nm=candidate["radius_nm"],
                n=candidate["n"],max_order=study["max_order"],force_irradiance_W_m2=irradiance_W_m2)
    jobs = {}
    for r in study["readings"]:
        t = r["angle_deg"]+candidate["groups"][r["group"]]["offset_deg"]
        if not study["slit_half_deg"]<=t<=180-study["slit_half_deg"]:
            raise ValueError("shifted aperture leaves polar range")
        jobs[tuple(r["counter"]),t] = dict(base,counter=dict(amplitude=r["counter"]),
                                           angles_deg=[t+study["slit_half_deg"]*v["x"] for v in samples])
    tasks = list(jobs.values())+[dict(base,counter=dict(amplitude=force_counter))]
    reports = [item["result"]["standing"] for item in solve(tasks)]
    angular = {k:q["angular"] for k,q in zip(jobs,reports)}
    predicted,errors = [],[]
    for r in study["readings"]:
        group = candidate["groups"][r["group"]]
        t = r["angle_deg"]+group["offset_deg"]
        fields = angular[tuple(r["counter"]),t]
        if len(fields)!=len(samples):
            raise ArithmeticError("angular quadrature incomplete")
        terms = [w*complex(*v[r["channel"]]) for w,v in zip(weights,fields)]
        y = complex(fsum(z.real for z in terms),fsum(z.imag for z in terms))
        y *= complex(*group["gain"])/total
        predicted.append(_json(y))
        errors.append(abs(y-complex(*r["observed"])))
    upper = max(errors)+study["margin"]
    if not isfinite(upper):
        raise ArithmeticError("nonfinite aperture residual")
    return dict(status="not_excluded" if upper<=study["error"] else "unresolved",
                source=study["source"],upper=upper,errors=errors,predicted=predicted,
                force_N=reports[-1]["longitudinal_N"])


def _weights(study,samples,force_counter,irradiance_W_m2):
    if {"slit_slope","slope_error","shared_slope","slit_phase_rad","phase_error_rad"} & set(study):
        raise ValueError("samples provide the complete slit weighting")
    if not 1<=len(samples)<=1024 or _real(irradiance_W_m2)<=0:
        raise ValueError("expected 1–1024 samples and positive irradiance")
    _pair(force_counter)
    weights = []
    for row in samples:
        if set(row)!={"x","weight"} or not -1<=_real(row["x"])<=1:
            raise ValueError("expected normalized slit coordinates and complex weights")
        weights.append(complex(*_pair(row["weight"])))
    total = complex(fsum(w.real for w in weights),fsum(w.imag for w in weights))
    if not abs(total) or not isfinite(abs(total)):
        raise ValueError("require finite nonzero complex throughput")
    return weights,total


def _operator(study,report,samples,weights,total,motion):
    def linearize(row):
        edge = study["slit_half_deg"]+motion
        if not edge<=row["angle_deg"]<=180-edge or row["channel"] not in ("S1","S2"):
            raise ValueError("invalid angular sample")
        v = [0j]*5
        error = 0.
        for sample,w in zip(samples,weights):
            t = row["angle_deg"]+study["slit_half_deg"]*sample["x"]
            terms = _field(report,complex(*row["counter"]),t,int(row["channel"]=="S2"),
                           0,motion,study["gain_error"])
            v = [a+(w/total)*b for a,b in zip(v,terms)]
            error += abs(w/total)*terms[-1]
        return (*v,error)
    return linearize


def propose(*,study,samples,force_counter,irradiance_W_m2,phases=32,force_window_N=None):
    """Propose a uniform sphere near an optional force window and replay its exact samples."""
    _validate(study)
    if type(phases)!=int or not 8<=phases<=128:
        raise ValueError("expected 8 to 128 phases")
    weights,total = _weights(study,samples,force_counter,irradiance_W_m2)
    report = _coefficients(**{k:study[k] for k in ("wavelength_nm","radius_nm","n",
                                                  "max_order","radius_error_nm","index_radius")})
    if report["status"]!="bounded":
        return dict(status="unresolved",reason="coefficient range")
    window = None
    if force_window_N is not None:
        lo,hi = force_window_N
        if _real(lo)>_real(hi):
            raise ValueError("force bounds out of order")
        c,r,d,_ = _force(report,study["wavelength_nm"],complex(*force_counter),irradiance_W_m2)
        scale = max(abs(c),abs(r),abs(d),abs(lo),abs(hi),1e-300)
        window = ([r/scale,d.real/scale,-d.imag/scale],(lo-c)/scale,(hi-c)/scale)

    linearize = _operator(study,report,samples,weights,total,study["offset_limit_deg"])
    result = _proposal(study,phases,window,linearize)
    if "candidate" not in result:
        return result
    candidate = result["candidate"]
    replay = check(study=study,samples=samples,force_counter=force_counter,
                   irradiance_W_m2=irradiance_W_m2,candidate=candidate)
    in_window = force_window_N is None or lo<=replay["force_N"]<=hi
    return dict(status=replay["status"] if in_window else "unresolved",
                candidate=candidate,replay=replay,in_window=in_window)


if __name__=="__main__":
    q = json.load(sys.stdin)
    json.dump((check if "candidate" in q else propose)(**q),sys.stdout,allow_nan=False)
