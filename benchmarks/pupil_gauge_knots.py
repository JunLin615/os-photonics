"""Nonuniform transitions around exact calibration lines, #7 comment 8228825988."""
from fractions import Fraction as F
import numpy as np
from pupil_gauge_spline import request, transfer, scatter, sample, columns, solve


def quadrature(size,n,method,point):
    grid,w = np.polynomial.legendre.leggauss(n)
    z = (24*(2*np.arange(size)[:,None]+1+grid)/size-24).ravel()
    source,response = sample(n,point,method,z)
    def evaluate(multipliers,order):
        y = np.array([float(F(t)) for t in multipliers]).reshape(2,order+1)
        poly = np.polynomial.polynomial.polyval(z/24,y.T).T
        residual = np.sum(source*(response-poly),axis=1)
        return .05*np.sum(abs(residual.reshape(size,n))@w)*(24/size)
    return evaluate


def main():
    data,_,exact,_,_,_ = request(exact=True)
    powers = [list(map(str,exact[i:8:2])) for i in (0,1)]
    point = np.array(list(map(float,exact)))
    baseline = point@data["optics"]["response_W"]["low"]
    standards = [-1,1,.5,0,-.5,-.75]
    duals = [quadrature(192,8,transfer,point),quadrature(384,12,scatter,point)]
    for size in (96,192):
        for spacing in (0,960,9600):
            nodes = {F(2*i,size)-1 for i in range(size+1)}
            if spacing:
                nodes.update(y for x in standards for d in (-1,1)
                             for y in [F(x)+F(d,spacing)] if -1<y<1)
            knots = sorted(nodes)
            grid = np.array(knots,dtype=float)
            first,moments = columns(8,len(grid)-1,point,transfer,grid)
            second,_ = columns(12,len(grid)-1,point,scatter,grid)
            assert np.sum(abs(first-second))<1e-9
            for order in (2,3):
                result = solve(offsets_nm=[-24,-8,8,24],scale_nm=24,anchor_nm=532,compensation_nm=450,
                               slope=.012,curvature=-.025,powers_by_state=powers,standards_x=standards,
                               order=order,maximum=.05,response_W=second.tolist(),grid_x=list(map(str,knots)))
                vector = np.array([float(F(x)) for x in result["modulation"]])
                assert max(abs(vector))<=.05 and all(vector[knots.index(x)]==0 for x in standards)
                assert np.max(abs((moments@vector).reshape(2,4)[:,:order+1]))<1e-13
                l,h = result["change_W"]
                assert abs(l-first@vector)<1e-9 and abs(l-second@vector)<1e-13
                estimates = [evaluate(result["multipliers"],order) for evaluate in duals]
                slope = float(F(result["max_slope_per_nm"]))
                print(size,spacing,order,l,h-l,baseline-l,slope,*estimates,flush=True)


if __name__=="__main__":
    main()
