"""Independent guard and calibrated outside lines on a moment meter."""
from fractions import Fraction as F
from math import lcm

from .pupil_budget import _span
from .pupil_guard import _pairs
from .pupil_spectrometer import _cuts
from .sector_pupil import _number


def _ray(vector):
    common = lcm(*(v.denominator for v in vector))
    return tuple(v.numerator*(common//v.denominator) for v in vector)


def _ratios(pairs,vertices):
    """Apply fractional-linear response curves without repeated reductions."""
    curves = []
    for num,den in pairs:
        both = _ray((*num,*den))
        curves.append((both[:len(num)],both[len(num):]))
    for v in vertices:
        weights = _ray(v)
        for top,bottom in curves:
            # Both positive common scales cancel in this ratio.
            yield F(sum(a*b for a,b in zip(top,weights)),
                    sum(a*b for a,b in zip(bottom,weights)))


def _integral(nodes,*curves):
    """Integrate a product of linear interpolants on the shared grid."""
    value = F(0)
    for i,(a,b) in enumerate(zip(nodes,nodes[1:])):
        coeff = [F(1)]
        for curve in curves:
            # Multiplication in local t=(wavelength-a)/(b-a).
            x,y = curve[i],curve[i+1]-curve[i]
            coeff = [u*x+v*y for u,v in zip(coeff+[0],[0]+coeff)]
        value += (b-a)*sum(c/(j+1) for j,c in enumerate(coeff))
    return value


def _spectrum(row):
    if "density_nm" not in row:
        return [_number(row["wavelength_nm"])],None
    if any(not isinstance(row[key],(list,tuple)) for key in ("wavelength_nm","density_nm")):
        raise ValueError("specify wavelength and power arrays for a finite band")
    nodes = list(map(_number,row["wavelength_nm"]))
    power = list(map(_number,row["density_nm"]))
    if (len(nodes)<2 or len(power)!=len(nodes) or min(power)<0 or not any(power)
            or any(a>=b for a,b in zip(nodes,nodes[1:]))):
        raise ValueError("use increasing knots and matching nonnegative, nonzero power density")
    return nodes,power


def _response(nodes,power,reading,normalization):
    def check(e,c):
        if not 0<e<=1 or abs(c)>1:
            raise ValueError("use positive passive efficiency and contrast in [-1,1]")
    if power is None:
        efficiency,contrast = map(_number,reading)
        check(efficiency,contrast)
        total = nodes[0]*efficiency/normalization
        return total*contrast,total
    if len(reading)!=2 or any(not isinstance(curve,(list,tuple)) for curve in reading):
        raise ValueError("finite bands require efficiency and contrast arrays")
    efficiency,contrast = [list(map(_number,curve)) for curve in reading]
    if len(efficiency)!=len(nodes) or len(contrast)!=len(nodes):
        raise ValueError("give efficiency and contrast at every outside knot")
    for e,c in zip(efficiency,contrast):
        check(e,c)
    area = normalization*_integral(nodes,power)
    return (_integral(nodes,power,nodes,efficiency,contrast)/area,
            _integral(nodes,power,nodes,efficiency)/area)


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
        spectra = [_spectrum(lines[k]) for k in bands]
        windows = sorted([(floor,ceiling)]+[(nodes[0],nodes[-1]) for nodes,_ in spectra])
        if windows[0][0]<=0 or any(b>=c for (_,b),(c,_) in zip(windows,windows[1:])):
            raise ValueError("require positive, disjoint spectral supports")
        self.weights = [_number(lines[k]["response_W"]) for k in bands]
        self.curves = {}
        for key,reading in responses.items():
            if set(reading)!=set(bands):
                raise ValueError("specify efficiency and contrast for every line")
            pairs = [_response(nodes,power,reading[band],normalization)
                     for band,(nodes,power) in zip(bands,spectra)]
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
            predictions.append(dict(id=key,ratio=_span(list(_ratios((lo,hi),vertices)))))
        return predictions
