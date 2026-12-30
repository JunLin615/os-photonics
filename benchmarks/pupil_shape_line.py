"""Two extra standard lines and continuous response shape, #7 comment 8228521047."""
import numpy as np
from scipy.optimize import linprog

from pupil_common import cases, check, system, references, net
from pupil_calibration_budget import standards
from os_photonics.pupil_shape_line import Study


def extra(level):
    rng = np.random.default_rng(13420+int(np.log10(level)))
    frames = []
    for x,split in ((-.5,"fit"),(-.75,"holdout")):
        t,c,b,r = map(int,rng.poisson([.8*level*(1+.012*x-.025*x*x)+300,level+500,3000,5000]))
        frames.append(dict(id=split,x=x,split=split,T=t,C=c,
                           dark=dict(id="dark"+split,T=b,C=r,duration_ratio=10)))
    base = references()
    for key in ("slope","curvature","amplitude"):
        del base[key]
    return dict(base,frames=frames,source="additional synthetic shape standards")


def independent(lines,result):
    l,h = -.032,.032
    if lines:
        audit = result["lines"]
        for row in lines["frames"]:
            x = row["x"]
            a,b = net(audit,row["id"],"T")
            c,d = net(audit,row["id"],"C")
            values = [(ratio/.8-1-.012*x+.025*x*x)/(x*(x-.5)*(x*x-1))
                      for ratio in (a/d,b/c)]
            l,h = max(l,min(values)),min(h,max(values))
            if row["split"]=="holdout":
                u,v = audit["holdout"][0]["ratio"]
                assert u<=.8*(1+.012*x-.025*x*x)<=v
    assert np.max(abs(np.array([l,h])-result["scale"]))<1e-12
    return l,h


def main():
    inputs = [case for case in cases(lambda **kw:None,False) if not case[6]]
    _,cal = list(standards())[-1]
    study = Study(meter=inputs[0][1]["meter"],calibration=cal)
    point = dict(amplitude=.8,slope=.012,curvature=-.025)
    basis = [0,.5,-1,-.5,1]
    for _,data,_,rays,model,args,_,floor,drift,_,truth in inputs:
        base = study.assess(**args)
        z,w,m,r = rays
        x = z/24
        for level in (0,10**6,10**8,10**10):
            lines = extra(level) if level else None
            result = study.enclose(**args,point=point,coefficients=basis,scale=[-.032,.032],lines=lines)
            l,h = independent(lines,result)
            lo,hi = result["residual_W"]
            assert l<=0<=h and lo<=truth<=hi
            for s in (l,0,h):
                adjusted = z,w*(1+s*x*(x-.5)*(x*x-1)/(1+.012*x-.025*x*x)),m,r
                _,_,cuts,weights = system(data,adjusted,model,args,base,.012,-.025)
                for sign in (1,-1):
                    trial = linprog(sign*weights,A_ub=cuts,b_ub=np.zeros(len(cuts)),
                                    A_eq=np.ones((1,9)),b_eq=[1],
                                    options={"primal_feasibility_tolerance":1e-10})
                    if trial.success:
                        assert lo-1e-10<=sign*trial.fun<=hi+1e-10
                    else:
                        assert trial.status==2 and s!=0
                if not level and s in (0,.032):
                    probe = study.probe(**args,point=point,coefficients=[s*t for t in basis])
                    view = dict(base,spectrum=dict(base["spectrum"],witness=probe["calibration"]))
                    limits = check(data,cal,adjusted,model,args,dict(probe,prediction=view))
                    assert lo<=limits[0]<=limits[1]<=hi
            print(floor,drift,level,l,h,lo,hi,lo>1e-9 and hi-lo+2e-9<1e-4,flush=True)


if __name__=="__main__":
    main()
