"""Can a common input allocation recover the transverse throughput? #7 8236323429."""
import json
from fractions import Fraction as F
from strip_y import LINES, angular_returns
from escape_transverse import metrics
from os_photonics.plate_coupling import vertices
from os_photonics.spot_shift import allocation


def sample(depths):
    scenarios = []
    for depth in depths:
        for rotate in (False,True):
            pairs = [[angular_returns((w,a,p,f,eta), depth,500.,panels=16,rotate=rotate)[0]
                      for f in (1.,0.)] for w,a,p,l,eta in LINES]
            scenarios.append(dict(depth_nm=depth,rotate=rotate,pairs=pairs))
    return scenarios


def study():
    scenarios = sample((500381.3,500000.,500100.))
    weights = [F(str(eta))*w for w,a,p,l,eta in LINES]
    result = allocation(cases=[s["pairs"] for s in scenarios],weights=weights,
                        ceiling=".08",signal_floor=".70")
    choices = vertices(powers=[1]*3,left_power="1.5",left_bounds=[[0,1]]*3)
    for record in scenarios:
        def replay(row):
            t = [f*F(a)+(1-f)*F(b) for f,(a,b) in zip(row,record["pairs"])]
            return metrics(list(map(float,t)))
        record["fixed"] = [replay(row) for row in choices]
        if result["status"] == "computed":
            r = replay(result["left"])
            assert r["share"] <= .08+1e-14 and r["signal"] >= .70-1e-14
            record["replay"] = r
    return dict(scenarios=scenarios,choices=choices,result=result)


if __name__ == "__main__":
    print(json.dumps(study(),allow_nan=False,default=str))
