"""One common efficiency scale from independent outside power standards."""
from fractions import Fraction as F
from .analyzer_swap import _Dark
from .sector_pupil import _interval,_number
from .pupil_budget import _span


class Scale:
    def __init__(self, *, source, kind, risk, amplitude, frames, independent, power_monitor,
                 stable_response, stable_dark, simultaneous, unsaturated, independent_poisson):
        a,b = _interval(amplitude)
        if (a<=0 or not isinstance(source,str) or not source.strip() or
                not 1e-12<=_number(risk)<1 or not 2<=len(frames)<=32 or
                {r["split"] for r in frames}!={"fit","holdout"}):
            raise ValueError("give positive tail scale, source, risk and fit/holdout frames")
        self.report = dict(source=source,kind=kind,risk=risk,counts={})
        self.fit = None
        if not all(flag is True for flag in (independent,power_monitor,stable_response,
                                            stable_dark,simultaneous,unsaturated,independent_poisson)):
            self.report.update(status="unresolved",reason="tail calibration assumptions")
            return
        self.peak = b
        bounds = dict(fit=(a,b),holdout=(a,b))
        seen = set()
        held = []
        for row in frames:
            key,split = row["id"],row["split"]
            dark = _Dark(row["dark"],1,risk/len(frames))
            factor = _number(row["ratio"])
            if (not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen
                    or factor<=0 or set(row)!={"id","split","T","C","ratio","dark"}):
                raise ValueError("give distinct frames and positive unit-scale ratios")
            seen.update((key,dark.key))
            net = dark.add(row)
            self.report["counts"][key] = dark.describe()
            lo,hi = bounds[split]
            if net:
                (p,q),(r,s) = net
                # T=g*factor*C. A zero pair supplies no information.
                if s:
                    lo = max(lo,p/(factor*s))
                elif p:
                    hi = F(0)
                if r:
                    hi = min(hi,q/(factor*r))
            else:
                hi = F(0)
            bounds[split] = lo,hi
            if split=="holdout":
                held.append((key,factor))
        l,h = bounds["fit"]
        if h<l:
            self.report.update(status="fit_mismatch")
            return
        self.fit = l,h
        u,v = bounds["holdout"]
        self.joint = max(l,u),min(h,v)
        ok = self.joint[0]<=self.joint[1]
        self.report.update(status="not_excluded" if ok else "holdout_mismatch",
                           fit_scale=_span(self.fit),joint_scale=_span(self.joint) if ok else [],
                           fit_exact=list(map(str,self.fit)),joint_exact=list(map(str,self.joint)) if ok else [],
                           holdout=[dict(id=k,ratio=_span([l*f,h*f])) for k,f in held])

    def lift(self,external,size):
        # Split one band's power across the two calibrated endpoints.
        # Guard channels and signed optical power depend only on their sum.
        if len(external.weights)!=1:
            raise ValueError("tail scale requires exactly one outside band")
        l,h = self.fit
        external.weights *= 2
        for pair in external.curves.values():
            for row in pair:
                x, = row
                row[:] = [l*x,h*x]
        for cuts in (external.fit,external.joint):
            cuts[:] = [(*plane,plane[-1]) for plane in cuts]
        external.held = [(key,tuple([*r,r[-1]] for r in low),tuple([*r,r[-1]] for r in high))
                         for key,low,high in external.held]
        a,b = self.joint
        if a>b:
            external.joint.append((F(1),)*(size+2))
        else:
            external.joint.extend([(*([F(0)]*size),a-l,a-h),(*([F(0)]*size),l-b,h-b)])

    def witness(self,point):
        p,q = point[-2:]
        a,b = self.joint
        gain = (self.fit[0]*p+self.fit[1]*q)/(p+q) if p+q else (a+b)/2
        if not a<=gain<=b:
            raise ArithmeticError("tail calibration witness mismatch")
        return str(gain)

    @staticmethod
    def project(point):
        return (*point[:-2],sum(point[-2:]))
