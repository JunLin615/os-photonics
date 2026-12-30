"""Fixed synthetic nondispersive profile study. Run --fit before replay."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
from radial_reference import reference, request
from os_photonics import solve

GEOMETRY = ((1j,[90,45,135]),(-1j,[45,135]))
SCALE = np.array([1e-4]*10+[3e-22])


def physical(x):
    r,n,k,g,h,t = map(float,x)
    return 142.08+.02*r, 1.5+.01j+.0001*complex(n,k), 1+.001*complex(g,h), .1*t


def independent(wave, x, gradient):
    r,index,gain,offset = physical(x)
    nodes, weights = np.polynomial.legendre.leggauss(16)
    readings = []
    for z,angles in GEOMETRY:
        points = np.array(angles)[:,None]+offset+.5*nodes
        out = reference(wave,r,gradient,counter=z,angles_deg=points.ravel(),mean=index)
        samples = out["amplitude"].reshape(-1,len(nodes),2)
        readings.extend((gain*np.einsum("ijk,j->ik",samples,weights/2)).ravel())
        if z == 1j:
            force = out["force"]
    return np.array(readings+[force])


def engine(wave, x, gradient):
    r,index,gain,offset = physical(x)
    jobs = []
    for z,angles in GEOMETRY:
        q = request(wave,r,gradient)
        for layer in q["layers"]:
            for key in ("n","outer_n"):
                if key in layer:
                    layer[key] = [index.real+gradient*(15 if key=="outer_n" else -17)/32,index.imag]
        jobs.append(dict(q,angles_deg=[a+offset for a in angles],slit_half_deg=.5,
                         counter=dict(amplitude=[0,z.imag])))
    readings = []
    for i,row in enumerate(solve(jobs)):
        standing = row["result"]["standing"]
        if not i:
            force = standing["longitudinal_N"]
        for field in standing["slit"]["angular"]:
            readings.extend(gain*complex(*field[key]) for key in ("S1","S2"))
    return np.array(readings+[force])


def fit():
    # Minimize a common normalized residual in the local tangent model.
    # Two fixed linearizations. The exact nonlinear replay is decisive.
    target = independent(532,np.zeros(6),.001)
    x = np.zeros(6)
    for _ in range(2):
        f = (independent(532,x,0)-target)/SCALE
        step = .0005
        jac = np.stack([(independent(532,x+e,0)-independent(532,x-e,0))/(2*step*SCALE)
                        for e in step*np.eye(6)],axis=1)
        def slack(y):
            return np.r_[y[-1]-abs(f+jac@(y[:-1]-x)),1-y[3]**2-y[4]**2]
        sol = minimize(lambda y:y[-1],np.r_[x,max(abs(f))],method="SLSQP",
                       bounds=[(-1,1)]*6+[(0,None)],
                       constraints=dict(type="ineq",fun=slack),
                       options=dict(maxiter=300,ftol=1e-10))
        print(sol.message,sol.fun,file=sys.stderr)
        if not sol.success:
            raise ArithmeticError("local search unresolved")
        x = sol.x[:-1]
    return x


def replay(wave,x):
    if not (x.shape == (6,) and max(abs(x)) <= 1 and np.hypot(*x[3:5]) <= 1):
        raise ValueError("parameters outside registered bounds")
    truth = independent(wave,np.zeros(6),.001)
    candidate = engine(wave,x,0)
    for left,right in ((truth,engine(wave,np.zeros(6),.001)),(candidate,independent(wave,x,0))):
        delta = abs(left-right)
        print(wave,"solver errors",max(delta[:-1]),delta[-1])
        if not (max(delta[:-1]) <= 1e-7 and delta[-1] <= 1e-28):
            raise ArithmeticError("inconsistent predictions")
    residual = abs(candidate-truth)
    print(wave,"amplitude errors",residual[:-1],"force error N",residual[-1],
          "all compatible",bool(np.all(residual<=SCALE)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--fit"]:
        print(json.dumps(fit().tolist()))
    else:
        x = np.asarray(json.loads(Path(__file__).with_name("radial_prediction.json").read_text()))
        print("frozen radius, index, gain, angle",physical(x))
        replay(532,x)
        if sys.argv[1:] != ["--training-only"]:
            replay(488,x)
