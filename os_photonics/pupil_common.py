"""Joint spectral witnesses for a meter and a reciprocal matched analyzer."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_conditioned import Study as Envelope
from .pupil_contrast import _basis
from .pupil_meter import _compare, _ratio
from .pupil_meter_lines import _ratios
from .pupil_swap_power import _root, _trace
from .sector_pupil import _number, _interval


def _bounds(edge):
    square = F(edge["odds_squared"])
    a,b = _root(square)
    return a,a if a*a==square else b


def _ranges(edges,visibility):
    roots = list(map(_bounds,edges))

    def project(i):
        u,v = roots[0][i],roots[1][1-i]
        if v<u:
            return None
        values = [(x-1)/(x+1)/k for k in visibility for x in (u,v)]
        return max(F(-1),min(values)),min(F(1),max(values))
    return project(0),project(1)


def _replay(swap,edges,q):
    # Reconstruct one gain at the chosen intrinsic contrast and visibility.
    vis = _interval(swap["visibility"])
    if q:
        u,v = _bounds(edges[0])[1],_bounds(edges[1])[0]
        low,high = sorted((x-1)/(x+1)/q for x in (u,v))
        vis = max(vis[0],low),min(vis[1],high)
    k = sum(vis)/2
    odds = (1+k*q)/(1-k*q)
    left,right = _interval(swap["gain_ratio"])
    rows = []
    for frame in swap["frames"]:
        dark = _Dark(frame["dark"],1,swap["risk"]/len(swap["frames"]))
        net = dark.add(frame)
        (a,b),(c,d) = net
        lo,hi = _interval(frame["drift"])
        sign = frame["sign"]
        left = max(left,a/d/hi/odds**sign)
        right = min(right,b/c/lo/odds**sign)
        rows.append((frame["id"],sign,(a/d,b/c),(lo,hi),net))
    if left>right or vis[0]>vis[1]:
        raise ArithmeticError("no joint swap replay")
    gain = (left+right)/2
    return dict(_trace(rows,gain*odds,gain/odds),visibility=str(k),contrast=str(q))


def _curves(meter,analyzer,model,region,shape=()):
    nodes = [_number(x)/_number(meter["scale_nm"]) for x in meter["offsets_nm"]]
    size = 2*len(nodes)
    extra = [F(x) if isinstance(x,str) else _number(x) for x in analyzer.get("outside_totals",())]

    def columns(key):
        pattern = [row[key] for row in model["channels"]]
        basis = list(_basis(nodes,meter["mixture_axes"],pattern[:size],max(2,len(shape)-1)))
        tail = [x*_number(y) for x,y in zip(extra,pattern[size:])]
        for d,c in region:
            yield [r[0]+d*r[1]+c*r[2]+sum(a*b for a,b in zip(r,shape)) for r in basis]+tail
    return list(zip(columns("difference"),columns("sum")))


class Study(Envelope):
    def joint(self,*,analyzer,swap,common_distribution,common_response):
        prediction = self.assess(analyzer=analyzer,swap=swap,common_distribution=common_distribution,
                                 common_response=common_response)
        result = dict(prediction=prediction,status="unresolved")
        edges = prediction.get("swap",{}).get("joint_odds_endpoints")
        if not edges or not self.fit.get("witness"):
            if prediction["status"].endswith("_mismatch"):
                result["status"] = prediction["status"]
            return result
        outer,_ = _ranges(edges,_interval(swap["visibility"]))
        model = prediction["transfer"]["model"]
        region = {(F(d),F(c)) for _,d,c in self.fit["calibration"]["joint_vertices"]}
        # The numerator and total are affine in calibration at fixed powers.
        # Each ratio extremum over this Cartesian relaxation occurs at vertices.
        values = list(_ratios(_curves(self._meter,analyzer,model,region),self.vertices))
        result.update(available_contrast=_span(values),required_contrast=_span(outer))
        if min(values)>outer[1] or max(values)<outer[0]:
            return dict(result,status="common_mismatch")
        return dict(result,**self._slice(analyzer,swap,prediction,self.fit["witness"],len(region)==1))

    def _slice(self,analyzer,swap,prediction,anchor,unique=False,shape=()):
        model = prediction["transfer"]["model"]
        edges = prediction["swap"]["joint_odds_endpoints"]
        outer,inner = _ranges(edges,_interval(swap["visibility"]))
        fixed = [(F(anchor["slope"]),F(anchor["curvature"]))]
        meter = deepcopy(self._meter)
        weights = analyzer["response_W"]
        n = 2*len(self.offsets)
        meter["response_W"] = weights[:n]
        for key,x in zip(self.bands,weights[n:]):
            meter["outside"]["lines"][key]["response_W"] = x
        curves = _curves(meter,analyzer,model,fixed,shape)

        def check(interval):
            if interval is None or interval[0]>interval[1]:
                return {}
            return _compare(**meter,region=fixed,shape=shape,joint_constraints=[(curves,*interval)],extrema=True)

        tested = check(inner)
        if "joint_extrema" not in tested:
            if "joint_extrema" in check(outer):
                return dict(fixed="roundoff_unresolved",status="unresolved")
            return dict(fixed="empty",status="common_mismatch" if unique else "unresolved")
        witnesses = tested["joint_extrema"]
        for edge in witnesses:
            powers = list(map(F,edge["powers"]))
            if not any(a*b for a,b in zip(curves[0][1],powers)):
                return dict(status="unresolved",fixed="zero_throughput")
            q = _ratio(curves[0],powers)
            edge["swap"] = _replay(swap,edges,q)
        return dict(status="witnessed",fixed="witnessed",joint_at_witness=witnesses)


def solve(*,meter,calibration,panels=1,**options):
    return Study(meter=meter,calibration=calibration,panels=panels).joint(**options)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
