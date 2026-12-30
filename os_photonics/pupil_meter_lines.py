"""Independent guard and calibrated outside lines on a moment meter."""
from fractions import Fraction as F

from .pupil_budget import _span
from .pupil_guard import _pairs,_ratio
from .pupil_spectrometer import _cuts
from .sector_pupil import _number


class Outside:
    def __init__(self,*,guard,guard_risk,lines,responses,same_distribution,kind,
                 floor,ceiling,normalization,settings,size):
        if kind!=guard["kind"] or not 1e-12<=_number(guard_risk)<1:
            raise ValueError("require matching guard kind and risk")
        self.report,rows = _pairs(**guard,alpha=guard_risk)
        self.valid = rows is not None and same_distribution is True
        if not self.valid:
            return
        bands = guard["bands"][1:]
        if set(lines)!=set(bands) or set(responses)!=set(settings):
            raise ValueError("calibrate every outside line and meter setting")
        wavelengths = [_number(lines[k]["wavelength_nm"]) for k in bands]
        if min(wavelengths)<=0 or any(floor<=x<=ceiling for x in wavelengths) or len(set(wavelengths))!=len(bands):
            raise ValueError("require distinct positive lines outside the core")
        self.weights = [_number(lines[k]["response_W"]) for k in bands]
        self.curves = {}
        for key,reading in responses.items():
            if set(reading)!=set(bands):
                raise ValueError("specify efficiency and contrast for every line")
            pairs = []
            for band,wl in zip(bands,wavelengths):
                efficiency,contrast = map(_number,reading[band])
                if not 0<efficiency<=1 or abs(contrast)>1:
                    raise ValueError("use positive passive line efficiency and contrast in [-1,1]")
                total = wl*efficiency/normalization
                pairs.append((total*contrast,total))
            self.curves[key] = tuple(map(list,zip(*pairs)))
        self.fit,self.joint,self.held = [],[],[]
        def expand(pair):
            return tuple([r[0]]*size+list(r[1:]) for r in pair)
        for key,split,low,high,probability in rows:
            lo,hi = expand(low),expand(high)
            faces,_ = _cuts(lo,hi,F(1),F(1),probability)
            self.joint.extend(faces)
            if split=="fit":
                self.fit.extend(faces)
            else:
                self.held.append((key,lo,hi))

    def predict(self,vertices):
        predictions = []
        for key,lo,hi in self.held:
            predictions.append(dict(id=key,ratio=_span([_ratio(side,p) for p in vertices for side in (lo,hi)])))
        return predictions
