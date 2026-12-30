"""Find a shared receiver witness from calibration observations alone."""
import json
import sys

from . import solve
from .complex_gain import _real, _pair
from .slit_gain import search
from .slit_replay import replay, _jobs


def fit(*, source, layers, steps, max_order, force_irradiance_W_m2,
        slit_half_deg, gain_center, gain_error, offset_limit_deg, amplitude_error,
        amplitude_margin, exposures, budget=512, slit_slope=0, slit_phase_rad=0):
    """Fit S1 and S2 with one shared angular zero. Ignore no supplied channels."""
    if not exposures or any(r.get("split") != "fit" or "force_N" in r or
                            _real(r["drift_deg"]) != 0 for r in exposures):
        raise ValueError("only fit rows with zero drift and no force are accepted")
    if sum(len(row["samples"]) for row in exposures) > 16:
        raise ValueError("at most 16 pairs")
    model = dict(source=source,layers=layers,steps=steps,max_order=max_order,
                 force_irradiance_W_m2=force_irradiance_W_m2,slit_half_deg=slit_half_deg,slit_slope=slit_slope,slit_phase_rad=slit_phase_rad)
    prior = dict(gain_center=gain_center,gain_error=gain_error)
    request = dict(**model,**prior,offset_limit_deg=offset_limit_deg,drift_limit_deg=0,
                   amplitude_error=amplitude_error,amplitude_margin=amplitude_margin,
                   force_error_N=0,force_margin_N=0,exposures=exposures)
    # Validate the entire calibration data even when search will exhaust its budget.
    jobs = _jobs(**request,gain=gain_center,offset_deg=0)
    channels = []
    for row,result in zip(exposures,solve(jobs)):
        slit = result["result"]["standing"]["slit"]
        channels.extend(dict(channel=k,slit=slit,angle_deg=s["angle_deg"],
                             observed=s[k],error=amplitude_error)
                        for s in row["samples"] for k in ("S1","S2"))
    report = search(slit=channels[0]["slit"],channels=channels,**prior,
                    offset_deg=[-offset_limit_deg,offset_limit_deg],budget=budget)
    answer = dict(source=source,search=report,status=report["status"])
    if report["status"] != "not_excluded":
        return answer
    u,v = _pair(report["gain"])
    a,b = _pair(gain_center)
    if (u-a)**2+(v-b)**2 > _real(gain_error)**2:
        return dict(answer,status="unresolved")
    witness = dict(request,gain=report["gain"],offset_deg=report["offset_deg"])
    check = replay(**witness)["fit"]
    if check["status"] != "within":
        return dict(answer,status="unresolved",verification=check)
    return dict(answer,verification=check,witness=witness)


if __name__ == "__main__":
    json.dump(fit(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
