"""Fixed endpoint substitutions on #1143, #7 comment 8224885349."""
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np
from os_photonics.pupil_attribution import compare
from os_photonics.pupil_records import audit
from pupil_transfer import offsets,oracle,line,matrix


def independent(n,m):
    x,w = np.polynomial.legendre.leggauss(n)
    grid,weights = np.polynomial.legendre.leggauss(m)
    transmission = np.zeros(8)
    mass = np.zeros(8)
    for i in range(3):
        for y,r in zip((x+1)/2,w/2):
            wl = 532+offsets[i]+16*y
            response = np.zeros(2)
            for du,a in zip(grid,weights):
                for dv,b in zip(grid,weights):
                    u,v = .735+.001*du,.001*dv
                    h = u*u+v*v
                    p,s = [matrix(wl,1,h,pol) for pol in ("p","s")]
                    # x and y linear inputs resolve into local p and s.
                    response += a*b/(4*h)*np.array([u*u*p+v*v*s,v*v*p+u*u*s])
            for j,f in ((i,1-y),(i+1,y)):
                transmission[2*j:2*j+2] += f*r*response
                mass[2*j:2*j+2] += f*r
    return np.r_[transmission/mass-.04,line(480,n//2)/.95,line(690,n//2)/.95]


if __name__=="__main__":
    coefficients = independent(16,5)
    assert np.max(abs(coefficients-independent(8,3)))<=1e-10
    for angle,fraction in ((32,.004),(-36,.014)):
        folder = Path(sys.argv[1])/str(angle)
        result = audit(folder/"plan.json",folder/"calibration.json",folder/"frames.csv")["result"]
        core = [0,17,24,0,16,0,0,23]
        weights = [float((1-Fraction(str(fraction)))*x/80) for x in core]+[0,fraction]
        report = compare(result=result,source="characteristic matrices",kind="numerical",
                         weights=weights,component_W=coefficients.tolist(),survival=.95)
        truth = (1-fraction)*oracle(16,5)+fraction*line(690,8)
        assert abs(report["reference_W"]-truth)<1e-10
        print(angle,truth,result["status"],flush=True)
        for side,target in zip(("lower","upper"),result["residual_W"]):
            terms = report[side]["increments_W"]
            print(side,report[side]["vertex"],{k:1000*x for k,x in terms.items()},flush=True)
            assert abs(truth+sum(terms.values())-target)<1e-12
            assert abs(terms["registration"])-1e-12<=abs(target-report[side]["steps_W"]["fitted_mask"])
