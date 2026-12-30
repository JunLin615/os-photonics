"""Independent efficiency scale for a finite tail, #7 comment 8227237519."""
from copy import deepcopy
from fractions import Fraction as F
import json
import sys
import numpy as np
from pupil_band import cases, references, predict, net, solve


def standards(level,seed):
    rng = np.random.default_rng(seed)
    frames = []
    for k,r in enumerate((.5,.8,.6)):
        t,c,a,b = map(int,rng.poisson([level*r+300,level+500,3000,5000]))
        frames.append(dict(id="r"+str(k),ratio=r,T=t,C=c,split="holdout" if k==2 else "fit",
                           dark=dict(id="dr"+str(k),T=a,C=b,duration_ratio=10)))
    return dict(source="synthetic outside reference",kind="synthetic",risk=.01,
                amplitude=[.8,1.2],independent=True,power_monitor=True,stable_response=True,
                stable_dark=True,simultaneous=True,unsaturated=True,independent_poisson=True,
                frames=frames)


def replay(rays,meter,tail,result):
    point = result["witness"]
    powers = np.array([float(F(x)) for x in point["powers"]])
    d,c,g = (float(F(point[x])) for x in ("slope","curvature","tail_scale"))
    assert len(powers)==9 and abs(sum(powers)-1)<1e-12
    def ratio(audit,row,value):
        key = row["id"]
        a,b = net(audit,key,"T")
        u,v = net(audit,key,"C")
        assert a/v-1e-12<=value<=b/u+1e-12
    for row in tail["frames"]:
        ratio(result["tail_standard"],row,g*row["ratio"])
    for row in meter["outside"]["guard"]["frames"]:
        ratio(result["guard"],row,np.array(row["signal"])[:,0]@[1-powers[-1],powers[-1]])
    powers[-1] *= g
    for row in meter["frames"]:
        key = row["id"]
        sample = point["replay"][key]
        contrast = meter["outside"]["responses"][key]["red"][1]
        share = predict(rays,powers,row,contrast,d,c,float(F(sample["visibility"])))
        assert abs(share-float(F(sample["share"])))<1e-12
        for port,rate in zip("TC",(share,1-share)):
            a,b = net(result,key,port)
            assert a-1e-5<=rate*float(F(sample["brightness"]))<=b+1e-5


if __name__=="__main__":
    for j,rays,meter,control,(truth,held,guard,f) in cases():
        for level in (10**6,10**8):
            tail = standards(level,311+j)
            if "--export" in sys.argv:
                print(json.dumps(dict(meter=meter,calibration=references(),tail_standard=tail)))
                raise SystemExit
            for known in (True,False):
                cal = references()
                if known:
                    cal.update(slope=[.012,.012],curvature=[-.025,-.025])
                result = solve(calibration=cal,meter=meter,tail_standard=tail)
                if result.get("witness"):
                    replay(rays,meter,tail,result)
                ok = result["status"]==("above" if truth>0 else "below")
                l,r = result["residual_W"]
                out = result["tail_standard"]["holdout"][0]["ratio"]
                for interval,target,budget in ((out,.6,.01),(result["outside_bounds"][0],f,1),
                        (result["holdout"][0]["share"],held,.01),
                        (result["guard_holdout"][0]["ratio"],guard,.003),
                        (result["calibration"]["holdout"][0]["ratio"],.8*(1+.012*.5-.025*.25),.01),
                        ((l,r),truth,1e-4)):
                    a,b = interval
                    assert a<=target<=b
                    ok &= b-a<=budget
                print(j,level,known,result["status"],[l,r],out[1]-out[0],ok and r-l<1e-4,flush=True)
                bad = deepcopy(tail)
                bad["frames"][-1]["T"] += level
                wrong = solve(calibration=cal,meter=meter,tail_standard=bad)
                assert wrong["status"]=="holdout_mismatch" and wrong["residual_W"]==[l,r]
                assert wrong["tail_standard"]["holdout"]==result["tail_standard"]["holdout"]
