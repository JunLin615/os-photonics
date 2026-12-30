"""Common calibration relaxation for held meter and matched swap readings."""
from fractions import Fraction as F
import json
import sys

from .pupil_budget import _span
from .pupil_common import Study as Common, _curves, _ranges
from .pupil_conditioned import _limits
from .pupil_meter import _compare
from .sector_pupil import _interval, _number


def _columns(conditions,guard,count):
    # A column contains all the cuts acting on one calibration vertex.
    for i in range(count):
        rows = list(guard)
        for pairs,lo,hi in conditions:
            num,den = pairs[i]
            rows.extend([[sign*(a-limit*b) for a,b in zip(num,den)]
                         for sign,limit in ((1,hi),(-1,lo))])
        yield rows


def _bound(columns,vertices,rays,objective):
    import numpy as np
    from scipy.optimize import linprog

    # Float LP chooses nonnegative multipliers. Re-evaluate a supporting
    # plane over every vertex pair exactly, without trusting solver status,
    # dual residuals, or the value of a nearly active inequality.
    powers = np.array(vertices,dtype=float).T
    matrix = np.hstack([np.array(c,dtype=float)@powers for c in columns])
    cost = np.tile(np.array(objective,dtype=float)@powers,len(columns))
    trial = linprog(cost,A_ub=matrix,b_ub=np.zeros(len(matrix)),
                    A_eq=np.ones((1,len(cost))),b_eq=[1],
                    options={"primal_feasibility_tolerance":1e-10,
                             "dual_feasibility_tolerance":1e-10})
    if not trial.success:
        return None
    multipliers = [max(F(0),F(str(-x))) for x in trial.ineqlin.marginals]
    def support(cuts):
        return [x+sum(y*m for y,m in zip(row,multipliers) if m)
                for x,row in zip(objective,zip(*cuts))]
    bound = _limits(map(support,columns),rays)[0]
    return bound,dict(lower_W=str(bound),multipliers=list(map(str,multipliers)))


class Study(Common):
    def outer(self,*,analyzer,swap,common_distribution,common_response):
        result = self.joint(analyzer=analyzer,swap=swap,common_distribution=common_distribution,
                            common_response=common_response)
        if "required_contrast" not in result or result["status"]=="common_mismatch":
            return result
        region,columns = self._planes(result,analyzer,swap)
        # Baseline: each coefficient may see a different calibration.
        loose = [[list(map(min,zip(*rows))) for rows in zip(*columns)]]
        weights = list(map(_number,analyzer["response_W"]))
        limits = list(_limits([weights],self.rays))
        report = {}
        for name,blocks in (("separate",loose),("shared",columns)):
            certificates = []
            for i,sign in enumerate((1,-1)):
                found = _bound(blocks,self.vertices,self.rays,[sign*x for x in weights])
                if found is None:
                    certificates.append(None)
                    continue
                value,certificate = found
                limits[i] = sign*max(sign*limits[i],value)
                certificates.append(certificate)
            if limits[0]>limits[1]:
                return dict(result,status="common_mismatch")
            report[name] = dict(residual_W=_span(limits),certificates=certificates)
        return dict(result,outer=report)

    def _planes(self,result,analyzer,swap):
        region = sorted({(F(d),F(c)) for _,d,c in self.fit["calibration"]["joint_vertices"]})
        transfer = result["prediction"]["transfer"]
        curves = _curves(self._meter,analyzer,transfer["model"],region)
        edges = result["prediction"]["swap"]["joint_odds_endpoints"]
        interval,_ = _ranges(edges,_interval(swap["visibility"]))

        def read(rows,guard):
            return list(_columns(rows+[(curves,*interval)],guard,len(region)))
        return region,_compare(**self._meter,region=region,cut_reader=read)


def solve(*,meter,calibration,panels=1,**options):
    return Study(meter=meter,calibration=calibration,panels=panels).outer(**options)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
