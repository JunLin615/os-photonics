"""Replay a concrete sphere and complex aperture quadrature via direct Mie fields."""
import json
import sys
from math import fsum,isfinite
from . import solve
from .complex_gain import _pair,_real
from .slit_solve import _validate_candidate,_json


def check(*,study,candidate,samples,force_counter,irradiance_W_m2):
    """Samples contain normalized coordinates x and unnormalized integration weights."""
    _validate_candidate(study,candidate)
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


if __name__=="__main__":
    json.dump(check(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
