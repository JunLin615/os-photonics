"""Response perturbations at fixed quadratic standards, #7 comment 8228404593."""
import json
import sys
import numpy as np
from scipy.optimize import linprog
from pupil_common import cases, check, system
from pupil_calibration_budget import standards
from os_photonics.pupil_shape import Study


def shapes():
    yield 0,0,[0]*5
    for power in range(3):
        for strength in (.0005,.002,.008,.032):
            for s in (strength,-strength):
                yield power,s,[0]*power+[0,s/2,-s,-s/2,s]


def main():
    export = "--example" in sys.argv
    inputs = [case for case in cases(lambda **kw:None,False) if not case[6]]
    _,cal = list(standards())[-1]
    setup = dict(meter=inputs[0][1]["meter"],calibration=cal)
    study = Study(**setup)
    point = dict(amplitude=.8,slope=.012,curvature=-.025)
    for _,data,_,rays,model,args,_,floor,drift,_,truth in inputs:
        base = study.assess(**args)
        candidates = []
        z,w,m,r = rays
        x = z/24
        for power,s,coefficients in shapes():
            assert all(row["x"]**(power+1)*(row["x"]-.5)*(row["x"]**2-1)==0
                       for row in cal["frames"])
            # On |x|<=1, |x^(k+1)(x-.5)(x²-1)| <= 1.5.
            assert 0<1-.037-1.5*abs(s) and 450*(1+.037+1.5*abs(s))<508
            if export and floor==1 and drift==1 and power==0 and s==.032:
                print(json.dumps(dict(setup,**args,point=point,coefficients=coefficients)))
                return
            response = 1+.012*x-.025*x*x
            change = s*x**(power+1)*(x-.5)*(x*x-1)
            assert max(abs(change-np.polynomial.polynomial.polyval(x,coefficients)))<1e-15
            adjusted = z,w*(response+change)/response,m,r
            _,_,cuts,weights = system(data,adjusted,model,args,base,.012,-.025)
            pair = []
            for sign in (1,-1):
                trial = linprog(sign*weights,A_ub=cuts,b_ub=np.zeros(len(cuts)),
                                A_eq=np.ones((1,9)),b_eq=[1],
                                options={"primal_feasibility_tolerance":1e-10})
                if trial.success:
                    pair.append(sign*trial.fun)
                else:
                    assert trial.status==2
            if pair:
                assert len(pair)==2
                candidates.append((pair,power,s,coefficients,adjusted))
        print(floor,drift,len(candidates),sum(a<0<b for (a,b),*_ in candidates),flush=True)
        selected = {0}
        for i,sign in enumerate((1,-1)):
            selected.add(min(range(len(candidates)),key=lambda k:sign*candidates[k][0][i]))
        for k in sorted(selected):
            pair,power,s,coefficients,adjusted = candidates[k]
            request = dict(args,point=point,coefficients=coefficients)
            probe = study.probe(**request)
            view = dict(base,spectrum=dict(base["spectrum"],witness=probe["calibration"]))
            limits = check(data,cal,adjusted,model,args,dict(probe,prediction=view))
            assert np.max(abs(np.array(limits)-pair))<1e-10
            if s==0:
                assert limits[0]<=truth<=limits[1]
            print("checked",power,s,limits,flush=True)


if __name__=="__main__":
    main()
