"""Finite-count paired references with a bounded color change. #7 8238069759."""
from fractions import Fraction as F
import json
import numpy as np
from color_report import cases, solve
from ramp_color import case


def held():
    rng = np.random.default_rng(63151)
    n = 10**10
    for sign in (-1,1):
        for i in range(8):
            colors = []
            data = case(n,sign,rng)
            for j,(s,t) in enumerate(((.12,1.002),(-.12,1.0015))):
                bg = n*np.array([.02,.03])
                light = t*n*np.array([.5*(1+sign*s),.5])
                ref = dict(id=f"pilot{j}", ports=rng.poisson(light+bg).tolist(),
                           dark=dict(id=f"dark{j}", ports=rng.poisson(4*bg).tolist(),
                                     duration_ratio=4))
                colors.append(dict(samples=list(data["states"][j]["cells"][0].values()),
                                   reference=ref, reference_share=[.498,.502], gain=[.86,1.14]))
            yield n,sign,i,dict(colors=colors,risk=.01,power_W=.001,reference_scale=[.995,1.005],
                                source="synthetic differential transfer",kind="synthetic",
                                independent=True,stationary=True,linear_poisson=True,
                                unsaturated=True,matched_samples=True,shared_gain=True,dual=True)


def study():
    for extra, rows in ((True,held()), (False,cases())):
        for n,sign,i,args in rows:
            previous = None
            for gap in ([0,.0005] if extra else [0,.0001,.0005,.001,.01]):
                result = solve(**dict(args, shared_ratio=False, scale_gap=gap, panels=16))
                if not gap and not extra:
                    old = solve(**dict(args,panels=16))
                    assert old["difference_W"] == result["difference_W"]
                data = dict(held=extra, n=n, sign=sign, i=i, gap=gap, status=result["status"])
                if result["difference_W"]:
                    lo,hi = map(F,result["difference_W"])
                    data.update(covers=lo<=F("2e-6")<=hi, positive=lo>0, negative=hi<0,
                                nested=not previous or lo<=previous[0]<=previous[1]<=hi,
                                power_W=[float(lo),float(hi)])
                    previous = lo,hi
                yield data


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
