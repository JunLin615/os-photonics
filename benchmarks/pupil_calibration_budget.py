"""Fixed reference-count budgets at unchanged swap settings, #7 comment 8228373122."""
from copy import deepcopy
import numpy as np

from pupil_common import cases, check, references
from os_photonics.pupil_signs import Study


def standards():
    rng = np.random.default_rng(13310)
    cal = references()
    previous = 1
    for factor in (1,10,100):
        if factor>previous:
            for row in cal["frames"]:
                x = row["x"]
                counts = [8e7*(1+.012*x-.025*x*x)+300,1e8+500,3000,5000]
                t,c,a,b = map(int,rng.poisson(np.array(counts)*(factor-previous)))
                row["T"] += t
                row["C"] += c
                row["dark"]["T"] += a
                row["dark"]["C"] += b
        previous = factor
        yield factor*10**8,deepcopy(cal)


def pass_power(interval,truth):
    lo,hi = interval
    assert lo<=truth<=hi
    return lo>0 and hi-lo<1e-4


def main():
    inputs = [case for case in cases(lambda **kw:None,False,include_truth=True) if not case[6]]
    for budget,cal in standards():
        study = Study(meter=inputs[0][1]["meter"],calibration=cal)
        for _,data,_,rays,model,args,_,floor,drift,_,truth,meter,guard,shares in inputs:
            initial = study.assess(**args)
            method = study.outer if pass_power(initial["swap"]["residual_W"],truth) else study.search
            result = method(**args)
            limits = check(data,cal,rays,model,args,result)
            prediction = result["prediction"]
            assert prediction["combined_risk"]==.04
            held = prediction["swap"]["holdout"]
            for row,true_share in zip(held,shares):
                lo,hi = row["share"]
                assert lo<=true_share<=hi and hi-lo<=.01
            for interval,true_ratio in ((study.fit["holdout"][0]["share"],meter),
                                         (study.fit["guard_holdout"][0]["ratio"],guard),
                                         (study.fit["calibration"]["holdout"][0]["ratio"],.7998)):
                assert interval[0]<=true_ratio<=interval[1]
            prior = prediction["swap"]["residual_W"]
            outer = result["outer"]["shared"]["residual_W"]
            assert outer[0]<=limits[0]<=limits[1]<=outer[1]
            assert outer[0]-1e-9<=truth<=outer[1]+1e-9
            guarded = [outer[0]-1e-9,outer[1]+1e-9]
            diagnosis = result.get("signs","unresolved")
            if pass_power(guarded,truth):
                diagnosis = "positive"
            print(budget,floor,drift,prior,pass_power(prior,truth),guarded,diagnosis,flush=True)


if __name__=="__main__":
    main()
