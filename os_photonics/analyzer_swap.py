"""Conditional two-port polarimetry with a common gain and varying flux."""
from fractions import Fraction as F
import json
import math
import sys

from .analyzer_counts import _vertices
from .analyzer_state import _axis, _nearest, _prediction
from .count_limits import _conditional, _mean_interval
from .pupil_budget import _span
from .pupil_analyzer import _project, _evaluate
from .sector_pupil import _interval, _number


def _share(p, gain):
    return p/(p+(1-p)*gain)


def _cuts(rows, lo, hi):
    cuts = []
    for axis, (a,b) in rows:
        cuts.append((axis, 2*_share(b, lo)-1))
        cuts.append((tuple(-x for x in axis), 1-2*_share(a, hi)))

    return cuts


def _solver(rows, lo, hi):
    cuts = _cuts(rows, lo, hi)

    def solve(extra=(), exact=False):
        point = _nearest(cuts+list(extra))
        if point is not None:
            return point if exact else dict(stokes_quv=list(map(float, point)))
    return solve


def _projector(rows, lo, hi, solve, point):
    # If the entire clipped polytope lies inside the ball, all linear
    # extrema come from its vertices. Keep the original bisection grid.
    planes = [(*axis,bound) for axis,bound in _cuts(rows,lo,hi)]
    for i in range(3):
        for sign in (-1,1):
            planes.append(tuple(F(sign if i == j else 0) for j in range(3))+(F(1),))
    corners = _vertices(planes)
    if not corners or any(sum(v*v for v in p) > 1 for p in corners):
        return lambda axis: _prediction(solve,axis,point)["share"]

    def project(axis):
        values = [(1+sum(a*b for a,b in zip(axis,p)))/2 for p in corners]
        n = 2**32
        return [max(0,math.ceil(n*min(values))-1)/n, min(n,math.floor(n*max(values))+1)/n]
    return project


def _gain(rows, indices, prior):
    # Opposite ideal axes make the underlying signal odds reciprocal.
    # Every endpoint is nonnegative, with p=0 or 1 handled separately.
    (x, a), (y, b) = (rows[i] for i in indices)
    if any(u+v for u,v in zip(x,y)):
        raise ValueError("swap settings must have opposite calibrated axes")
    limits = list(prior)
    for i in (0, 1):
        if a[i] in (0,1) or b[i] in (0,1):
            continue
        square = a[i]*b[i]/((1-a[i])*(1-b[i]))
        if not prior[0]**2 <= square <= prior[1]**2:
            if (i == 0 and square > prior[1]**2) or (i == 1 and square < prior[0]**2):
                return None
            continue
        low, high = prior
        for _ in range(48):
            mid = (low+high)/2
            if mid*mid <= square:
                low = mid
            else:
                high = mid
        limits[i] = (low, high)[i]
    return limits if limits[0] <= limits[1] else None


class _Dark:
    """Shared blocked means. Relax across rows only for outer bounds."""

    def __init__(self, dark, n, alpha, *, raw_risk=None):
        self.raw_risk = raw_risk
        if (set(dark) != {"T","C","duration_ratio","id"} or
                not isinstance(dark["id"],str) or not dark["id"].strip()):
            raise ValueError("expected blocked T,C pair with ID and duration ratio")
        ratio = _number(dark["duration_ratio"])
        if not 1e-9 <= ratio <= 1e9:
            raise ValueError("invalid blocked/science duration ratio")
        self.threshold = math.log(4*(n+1)/alpha)
        self.off = self._bounds(dark, ratio)
        self.on = {}
        self.key = dark["id"]

    def _bounds(self, row, ratio=1):
        intervals = {}
        for name in ("T","C"):
            count = row[name]
            if type(count) is not int or not 0 <= count <= 10**12:
                raise ValueError("expected raw Poisson counts")
            if self.raw_risk is None:
                pair = _mean_interval(count, self.threshold)
            else:
                from .count_decimal import interval
                pair = interval(count, risk=self.raw_risk)["bounds"]
            intervals[name] = tuple(F(x)/ratio for x in pair)
        return intervals

    def add(self, row):
        if row["id"] == self.key:
            raise ValueError("blocked frame reused")
        self.on[row["id"]] = self._bounds(row)
        return self.net(row["id"], self.off)

    def net(self, key, offsets):
        result = []
        for name,(a,b) in self.on[key].items():
            low, high = offsets[name]
            if b < low:
                return None
            result.append((max(F(0),a-high), b-low))
        return result

    @staticmethod
    def probability(net):
        (a,b),(c,d) = net
        # A zero total is uninformative, including when both means can vanish.
        return a/(a+d) if a else F(0), b/(b+c) if c else F(1)

    def describe(self):
        return dict(dark_mean={k:_span(v) for k,v in self.off.items()},
                    on_means={i:{k:_span(v) for k,v in row.items()} for i,row in self.on.items()})

    def witness(self, frames, gain):
        offsets = {}
        for key,(a,b) in self.off.items():
            high = min(b,min(row[key][1] for row in self.on.values()))
            if high < a:
                return None
            mean = (a+high)/2
            offsets[key] = mean,mean
        net = {i:self.net(i,offsets) for i in self.on}
        rows = [(_axis(row["analyzer_quv"]),self.probability(net[row["id"]])) for row in frames]
        point = _solver(rows,gain,gain)(exact=True)
        if point is None:
            return None
        flux = {}
        for row,(axis,_) in zip(frames,rows):
            f = (1+sum(x*y for x,y in zip(axis,point)))/2
            bounds = [(a/w,b/w) for (a,b),w in zip(net[row["id"]],(gain*f,1-f)) if w]
            low, high = max(a for a,b in bounds), min(b for a,b in bounds)
            if low > high:
                raise ArithmeticError("inconsistent common-background witness")
            flux[row["id"]] = float((low+high)/2)
        return dict(stokes_quv=list(map(float,point)), gain=float(gain), full_C=flux,
                    dark={k:float(v[0]) for k,v in offsets.items()})


def compare(*, source, kind, frames, swap, gain_ratio, alpha, independent_dark_free=None,
            dark=None, stable_poisson_background=None,
            simultaneous, unsaturated, common_response, panels=4, tangents=4):
    """Enclose fit projections and check held rows at one unknown T/C gain."""
    if not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured"):
        raise ValueError("declare acquisition provenance and kind")
    report = dict(source=source, kind=kind, alpha=alpha, gain_ratio=gain_ratio, swap=swap)
    if dark is not None and independent_dark_free is not None:
        raise ValueError("choose a blocked or dark-free model")
    assumption = independent_dark_free if dark is None else stable_poisson_background
    if any(flag is not True for flag in (assumption, simultaneous, unsaturated, common_response)):
        return dict(report, status="unresolved", reason="dark, timing, clipping or gain assumption")
    prior = _interval(gain_ratio)
    if (prior[0] <= 0 or not 1e-12 <= _number(alpha) < 1 or
            not isinstance(frames,list) or not 3 <= len(frames) <= 12 or
            any(type(n) is not int or n <= 0 for n in (panels,tangents))):
        raise ValueError("expected positive gain, fixed risk, 3–12 frames and positive subdivisions")
    fit, held, names = [], [], {}
    threshold = math.log(2*len(frames)/alpha)
    intervals = {}
    background = _Dark(dark,len(frames),alpha) if dark is not None else None
    conflicts = set()
    for row in frames:
        key = row["id"]
        if (not isinstance(key,str) or not key.strip() or key in intervals or
                set(row) != {"id","split","analyzer_quv","T","C"} or
                row["split"] not in ("fit","holdout") or
                any(type(n) is not int or not 0 <= n <= 10**12 for n in (row["T"],row["C"]))):
            raise ValueError("provide distinct IDs, split, axis and two raw integers")
        if background is None:
            p = tuple(map(F, _conditional(row["T"], row["C"], threshold)))
        else:
            net = background.add(row)
            if net is None:
                conflicts.add(key)
                p = F(0),F(1)
            else:
                p = background.probability(net)
        intervals[key] = _span(p)
        record = _axis(row["analyzer_quv"]), p
        if row["split"] == "fit":
            names[key] = len(fit)
            fit.append(record)
        else:
            held.append((key, record))
    if (not held or not isinstance(swap,(list,tuple)) or len(swap) != 2 or
            swap[0] == swap[1] or any(name not in names for name in swap)):
        raise ValueError("use two distinct fit IDs for the swap and reserve a holdout")
    report.update(probabilities=intervals, panels=panels, tangents=tangents)
    if background is not None:
        report.update(**background.describe(), dark_conflicts=sorted(conflicts))
        if conflicts.intersection(names):
            return dict(report,status="fit_mismatch")
    gain = _gain(fit, [names[name] for name in swap], prior)
    if gain is None:
        return dict(report, status="fit_mismatch")
    report["calibrated_ratio"] = _span(gain)
    edges = [gain[0]+(gain[1]-gain[0])*i/panels for i in range(panels+1)]
    feasible, witness = [], None
    joint = fit+[row for _,row in held]
    compatible = False
    for lo,hi in zip(edges,edges[1:]):
        solve = _solver(fit,lo,hi)
        point = solve()
        if point is None:
            continue
        feasible.append(_projector(fit,lo,hi,solve,point))
        if not conflicts and _solver(joint,lo,hi)() is not None:
            compatible = True
            if witness is None:
                g = (lo+hi)/2
                if background is not None:
                    witness = background.witness(frames,g)
                else:
                    state = _solver(joint,g,g)()
                    if state is not None:
                        witness = dict(state, gain=float(g))
    if not feasible:
        return dict(report, status="fit_mismatch")

    def projection(axis):
        bounds = [project(axis) for project in feasible]
        return [min(low for low,_ in bounds),max(high for _,high in bounds)]

    axes = [row["analyzer_quv"] for row in frames if row["split"] == "fit"]
    projected = _project(axes, tangents, projection)
    status = "not_excluded" if witness else "unresolved" if compatible else "holdout_mismatch"
    predictions = [dict(id=key,share=projection(axis)) for key,(axis,_) in held]
    return dict(report, status=status, joint_witness=witness, fit_panels=len(feasible),
                holdout=predictions, **projected)


def solve(*, alpha, analyzer, observation, **options):
    """Use one fixed family across the target analyzer and the pilot."""
    if "alpha" in observation or "alpha" in analyzer or not 2e-12 <= _number(alpha) < 1:
        raise ValueError("use one family risk in [2e-12,1)")
    result = compare(**analyzer,alpha=alpha/2)
    state = dict(audit={k:v for k,v in result.items() if k not in ("Q","U","projections")})
    if "projections" in result:
        state.update({k:result[k] for k in ("Q","U","projections")})
    return dict(_evaluate(state=state,observation=dict(observation,alpha=alpha/2),**options),alpha=alpha)


if __name__ == "__main__":
    request = json.load(sys.stdin)
    print(json.dumps((solve if "observation" in request else compare)(**request),allow_nan=False))
