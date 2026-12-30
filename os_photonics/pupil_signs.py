"""Search the vertices of the joint response calibration for opposite signs."""
from fractions import Fraction as F
import json
import sys

from .pupil_outer import Study as Outer
from .sector_pupil import _number


class Study(Outer):
    def search(self,*,analyzer,swap,common_distribution,common_response):
        result = self.outer(analyzer=analyzer,swap=swap,common_distribution=common_distribution,
                            common_response=common_response)
        if "outer" not in result:
            return result
        import numpy as np
        from scipy.optimize import linprog

        region,columns = self._planes(result,analyzer,swap)
        calibration = self.fit["calibration"]["joint_vertices"]
        amplitudes = {(F(d),F(c)):a for a,d,c in calibration}
        weights = np.asarray(analyzer["response_W"],dtype=float)
        candidates = []
        for direction in (1,-1):
            ranked = []
            for (d,c),cuts in zip(region,columns):
                trial = linprog(direction*weights,A_ub=np.asarray(cuts,dtype=float),
                                b_ub=np.zeros(len(cuts)),A_eq=np.ones((1,len(weights))),b_eq=[1],
                                options={"primal_feasibility_tolerance":1e-10,
                                         "dual_feasibility_tolerance":1e-10})
                if trial.success:
                    ranked.append((trial.fun,d,c))
            for _,d,c in sorted(ranked):
                anchor = dict(amplitude=amplitudes[d,c],slope=str(d),curvature=str(c))
                fixed = self._slice(analyzer,swap,result["prediction"],anchor)
                if fixed["status"]=="witnessed":
                    candidates.append(dict(calibration=anchor,edges=fixed["joint_at_witness"]))
                    break
        if "joint_at_witness" in result:
            anchor = {k:self.fit["witness"][k] for k in ("amplitude","slope","curvature")}
            candidates.append(dict(calibration=anchor,edges=result["joint_at_witness"]))
        if not candidates:
            return dict(result,signs="unresolved")
        lo,hi = [select(F(row["edges"][i]["residual_W"]) for row in candidates)
                 for i,select in enumerate((min,max))]
        error = _number(swap["error_W"])
        return dict(result,status="witnessed",signs="opposite" if lo < -error and hi > error else "unresolved",
                    samples=candidates,sampled_extrema_W=[str(lo),str(hi)])


def solve(*,meter,calibration,panels=1,**options):
    return Study(meter=meter,calibration=calibration,panels=panels).search(**options)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
