"""Link independent hat counts and stationary pupil exposures without a copied error."""
import json
import sys

from .pupil_budget import _span
from .pupil_channel_hats import solve as calibrate
from .pupil_moment_channel import _pooled, solve as read
from .sector_pupil import _number, _interval


def _response(data):
    if (set(data)!={"id","anchor_nm","scale_nm","tail_nm","states","maximum"}
            or not isinstance(data["id"],str) or not data["id"].strip()
            or len(data["states"])!=2 or not isinstance(data["states"],(tuple,list))
            or not all(isinstance(x,str) and x.strip() for x in data["states"])
            or len(set(data["states"]))!=2):
        raise ValueError("give a response ID, ordered states and spectral coordinates")
    center,width,tail,cap = map(_number,(data["anchor_nm"],data["scale_nm"],
                                        data["tail_nm"],data["maximum"]))
    if not 0<width<center or tail<=0 or abs(tail-center)<=width or not 0<=cap<1:
        raise ValueError("check core scale, separate tail wavelength and modulation cap")


def solve(*,calibration,science,stable_transfer,frame_risk,risk):
    """Apply one calibration and check single-frame vs pooled contrast compatibility."""
    cal,obs = dict(calibration),dict(science)
    if "contrast_error" in obs:
        raise ValueError("derive contrast error only from raw calibration frames")
    for record in (cal,obs):
        _response(record["response"])
    response = cal.pop("response")
    if (response!=obs.pop("response") or cal["maximum"]!=response["maximum"]
            or cal["kind"]!=obs["kind"] or cal["model"]!=obs["model"]):
        raise ValueError("match response, modulation, data kind and optical model")
    allocation = sum(map(_number,(frame_risk,cal["risk"],obs["risk"])))
    if not 1e-12<=_number(frame_risk)<1 or not allocation<=_number(risk)<1:
        raise ValueError("include calibration, pooled and frame risks in the total")
    seen = set()
    for group in (cal,obs):
        for row in group["frames"]:
            for key in (row["id"],row["dark"]["id"]):
                if not isinstance(key,str) or not key.strip() or key.strip()!=key or key in seen:
                    raise ValueError("use globally distinct bright and dark frame IDs")
                seen.add(key)
    result = dict(response=response,risk=risk,frame_risk=frame_risk,kind=cal["kind"],
                  calibration_source=cal["source"],science_source=obs["source"])
    if stable_transfer is not True:
        return dict(result,status="unresolved")
    fit = calibrate(**cal)
    result["calibration"] = fit
    if fit["status"]!="outer_only":
        return dict(result,status="calibration_"+fit["status"])
    accepted = read(**obs,contrast_error=fit["contrast_error"])
    if accepted["status"]!="outer_only":
        return dict(result,status="science_"+accepted["status"])
    frames = obs["frames"]
    g,h = _interval(obs["gain"])
    _,(lo,hi) = _pooled(frames,obs["risk"],g,h)
    result["frame_contrast"] = {}
    for row in frames:
        _,pair = _pooled([row],frame_risk/len(frames),g,h)
        if pair is None:
            return dict(result,status="frame_count_mismatch",frame=row["id"])
        result["frame_contrast"][row["id"]] = _span(pair)
        lo,hi = max(lo,pair[0]),min(hi,pair[1])
    if lo>hi:
        return dict(result,status="frame_contrast_mismatch")
    return dict(result,status="outer_only",common_contrast=_span([lo,hi]),science=accepted)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
