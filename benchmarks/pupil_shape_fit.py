"""Joint calibration of a quartic correction, #7 comment 8228588321."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from pupil_common import cases, check, net
from pupil_shape_line import extra, standards
from os_photonics.pupil_shape_fit import Study


def verify(cal,lines,study,result):
    audit = result["lines"]
    for stage in ("fit","joint"):
        rows,limits = [],[]
        for source,readings in ((cal,study.fit["calibration"]),(lines,audit)):
            for row in source["frames"]:
                if stage=="fit" and row["split"]!="fit":
                    continue
                x = row["x"]
                a,b = net(readings,row["id"],"T")
                c,d = net(readings,row["id"],"C")
                v = np.array([1,x,x*x,x*(x-.5)*(x*x-1)])
                rows.extend([v,-v])
                limits.extend([b/c,-a/d])
                assert a/d<=.8*(1+.012*x-.025*x*x)<=b/c
        for i,(l,h) in enumerate((cal["slope"],cal["curvature"],[-.032,.032]),1):
            rows.extend([np.eye(4)[i]-h*np.eye(4)[0],-np.eye(4)[i]+l*np.eye(4)[0]])
            limits.extend([0,0])
        vertices = np.array([[float(F(v)) for v in p] for p in audit[stage+"_vertices"]])
        points = np.array([[1/u,d/u,c/u,t/u] for u,d,c,t in vertices])
        assert np.max(np.array(rows)@points.T-np.array(limits)[:,None])<1e-12
        for axis in np.r_[np.eye(4),-np.eye(4)]:
            lp = linprog(axis,A_ub=rows,b_ub=limits,bounds=[cal["amplitude"]]+[(None,None)]*3,
                         options={"primal_feasibility_tolerance":1e-10})
            assert lp.success and abs(lp.fun-min(points@axis))<1e-10
    lo,hi = audit["holdout"][0]["ratio"]
    assert lo<=.8*(1-.012*.75-.025*.75**2)<=hi


def main():
    inputs = [case for case in cases(lambda **kw:None,False) if not case[6]]
    _,cal = list(standards())[-1]
    study = Study(meter=inputs[0][1]["meter"],calibration=cal)
    for _,data,_,rays,model,args,_,floor,drift,_,truth in inputs:
        base = study.assess(**args)
        point = dict(amplitude=.8,slope=.012,curvature=-.025)
        probe = study.probe(**args,point=point,coefficients=[0,0,0])
        view = dict(base,spectrum=dict(base["spectrum"],witness=probe["calibration"]))
        limits = check(data,cal,rays,model,args,dict(probe,prediction=view))
        for level in (10**8,10**10):
            lines = extra(level)
            result = study.enclose(**args,lines=lines,coefficients=[0,.5,-1,-.5,1],scale=[-.032,.032])
            verify(cal,lines,study,result)
            lo,hi = result["residual_W"]
            assert lo<=limits[0]<=truth<=limits[1]<=hi
            audit = result["lines"]
            print(floor,drift,level,len(audit["joint_vertices"]),audit["joint_scale"],
                  lo,hi,lo>1e-9 and hi-lo+2e-9<1e-4,limits[0]<-1e-9,flush=True)


if __name__=="__main__":
    main()
