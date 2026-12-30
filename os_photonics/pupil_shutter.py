"""Project a calibrated power fit onto either of two registered shutters."""
from copy import deepcopy
import json
import sys
from .pupil_budget import _span
from .pupil_registration import solve as register
from .pupil_standard import solve as measure
from .sector_pupil import _number


class Study:
    """Reuse a fixed count fit and two optical columns across pilot scenarios."""

    def __init__(self,*,meter,calibration,optics,panels=1,tail_standard=None):
        if ("response_W" in meter or "fixed_W" in meter or meter["knot_fractions"] is not None):
            raise ValueError("use free powers without an assigned optical response")
        self.kind = meter["kind"]
        if (not isinstance(optics["source"],str) or not optics["source"].strip()
                or optics["kind"] not in ("numerical","analytic","synthetic","measured")
                or set(optics["response_W"])!={"low","high"}):
            raise ValueError("give response provenance and both optical alternatives")
        self.optics = deepcopy(optics)
        self.error = _number(optics["error_W"])
        period,width = _number(optics["period_u"]),_number(optics["blocked_u"])
        if not 0<width<period<=2 or self.error<0:
            raise ValueError("require positive stripe geometry and nonnegative error")
        self.geometry = period,width
        size = 2*len(meter["offsets_nm"])
        outside = meter.get("outside")
        bands = outside["guard"]["bands"][1:] if outside else []
        self.fits = {}
        for name,column in optics["response_W"].items():
            if len(column)!=size+len(bands):
                raise ValueError("supply one signed response per knot state and outside band")
            data = deepcopy(meter)
            data["response_W"] = column[:size]
            for key,value in zip(bands,column[size:]):
                row = data["outside"]["lines"][key]
                if "response_W" in row:
                    raise ValueError("outside responses belong only in the optical columns")
                row["response_W"] = value
            self.fits[name] = measure(meter=data,calibration=calibration,panels=panels,
                                      tail_standard=tail_standard,joint_extrema=True)

    def assess(self,*,registration,common_geometry,common_distribution):
        if common_geometry is not True or common_distribution is not True:
            return dict(status="unresolved",reason="confirm shared geometry and illumination")
        if (registration["kind"]!=self.kind or
                tuple(_number(registration[k]) for k in ("period_u","blocked_u"))!=self.geometry):
            raise ValueError("match registration geometry and count provenance")
        pilot = register(**registration)
        risk = _number(self.fits["low"]["combined_risk"])+_number(registration["alpha"])
        if registration.get("fiducial") is not None:
            risk += _number(registration["fiducial"]["alpha"])
        if risk>=1:
            raise ValueError("reserve pilot and meter risks")
        report = dict(pilot=pilot,combined_risk=_span([risk])[1],optics=deepcopy(self.optics))
        if pilot["status"]!="not_excluded":
            return dict(report,status=pilot["status"])
        options = {k:deepcopy(self.fits[k]) for k in pilot["compatible"]}
        report["options"] = options
        first = next(iter(options.values()))
        if first.get("residual_W") is None:
            return dict(report,status=first["status"])
        # One bound on each column suffices since all powers are
        # nonnegative and sum to one. These use fit-only vertices.
        low = min(_number(row["residual_W"][0]) for row in options.values())-self.error
        high = max(_number(row["residual_W"][1]) for row in options.values())+self.error
        status = "above" if low>0 else "below" if high<0 else "unresolved"
        if first["witness"] is None:
            status = first["status"]
        return dict(report,status=status,residual_W=_span([low,high]))


def solve(*,registration,common_geometry,common_distribution,**kwargs):
    return Study(**kwargs).assess(registration=registration,common_geometry=common_geometry,
                                  common_distribution=common_distribution)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
