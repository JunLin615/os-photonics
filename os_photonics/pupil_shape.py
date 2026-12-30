"""Fixed spectral response perturbations invisible at all reference lines."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys
from .pupil_common import Study as Common
from .pupil_standard import _calibrate
from .sector_pupil import _number


class Study(Common):
    def __init__(self,*,meter,calibration,panels=1):
        super().__init__(meter=meter,calibration=calibration,panels=panels)
        self._calibration = deepcopy(calibration)

    def probe(self,*,analyzer,swap,common_distribution,common_response,point,coefficients):
        base = self.assess(analyzer=analyzer,swap=swap,common_distribution=common_distribution,
                           common_response=common_response)
        if not base.get("swap",{}).get("joint_odds_endpoints"):
            return dict(status="unresolved",reason="need a nominal readout and positive total")
        status,values = self._validate(point,coefficients)
        if status!="valid":
            return dict(status=status)
        a,d,c,shape = values
        anchor = dict(amplitude=str(a),slope=str(d),curvature=str(c))
        tested = self._slice(analyzer,swap,base,anchor,shape=shape)
        return dict(tested,calibration=anchor,coefficients=coefficients,
                    combined_risk=base["combined_risk"])

    def _validate(self,point,coefficients,multiplier=1):
        a,d,c = [_number(point[key]) for key in ("amplitude","slope","curvature")]
        if a<=0 or not 3<=len(coefficients)<=9:
            raise ValueError("give positive amplitude and 3 to 9 polynomial coefficients")
        shape = [multiplier*_number(x) for x in coefficients]
        _,_,planes = _calibrate(**self._calibration)
        if not planes or any(a*(x+y*d+z*c)>b for x,y,z,b in planes):
            return "point_mismatch",None
        for row in self._calibration["frames"]:
            x = _number(row["x"])
            if sum(v*x**i for i,v in enumerate(shape)):
                raise ValueError("perturbation must vanish at every standard")
        if not self._passive(d,c,shape):
            return "unresolved",None
        return "valid",(a,d,c,shape)

    def _passive(self,d,c,shape):
        # Conservative bound on the normalized photon response for |x|<=1.
        # Its ratio to wavelength gives the efficiency up to compensation_nm.
        response = list(shape)
        response[0] += 1
        response[1] += d
        response[2] += c
        pad = sum(i*abs(v) for i,v in enumerate(response))/64
        values = [sum(v*F(x,32)**i for i,v in enumerate(response)) for x in range(-32,33)]
        minimum = _number(self._meter["anchor_nm"])-_number(self.scale)
        return min(values)>pad and (max(values)+pad)*_number(self._meter["compensation_nm"])<=minimum


def solve(*,meter,calibration,panels=1,**options):
    return Study(meter=meter,calibration=calibration,panels=panels).probe(**options)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
