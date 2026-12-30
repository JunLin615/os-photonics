"""Independent numerical checks of stationary and monitored analyzer shares."""
from random import Random

import numpy as np
from scipy.optimize import minimize,LinearConstraint

from os_photonics.analyzer_state import compare, monitored


def check(rand):
    state = np.array([rand.uniform(-.45,.45) for _ in range(3)])
    axes = [[1,0,0],[0,.8,-.6],[0,.6,.8],[.6,0,.8],[0,-1,0],[.3,-.4,.5]]
    rand.shuffle(axes)
    rows,linear,limits = [],[],[]
    # Coordinates S, 200/full_T, 200*dark_T/full_T, 200/full_C, 200*dark_C/full_C.
    for i,axis in enumerate(axes):
        row = dict(saturated=False,analyzer_quv=axis,split="fit" if i<5 else "holdout")
        for channel,sign,gain,dark,start in [("T",1,200,4,3),("C",-1,160,8,5)]:
            mean = dark+gain*(1+sign*np.dot(axis,state))/2
            lo,hi = int(mean)-2,int(mean)+3
            row[channel] = [lo,hi]
            if i<5:
                for count,side in [(lo,1),(hi,-1)]:
                    plane = np.zeros(7)
                    plane[:3] = -sign*np.array(axis)
                    plane[start:start+2] = [count/100,-.01]
                    linear.append(side*plane)
                    limits.append(side)
        rows.append(row)
    for start in (3,5):
        plane = np.zeros(7)
        plane[start:start+2] = [-12,1]
        linear.append(plane)
        limits.append(0)
    params = dict(source="synthetic stationary beam",full_T=[170,230],full_C=[140,180],
                  dark_T=[0,12],dark_C=[0,12],readings=rows)
    out = compare(**params)
    assert out["status"]=="not_excluded"
    bounds = [(-1,1)]*3+[(200/230,200/170),(0,None),(200/180,200/140),(0,None)]
    constraints = [LinearConstraint(linear,-np.inf,limits),
                   dict(type="ineq",fun=lambda x:1-np.dot(x[:3],x[:3]))]
    for i,sign in enumerate([1,-1]):
        result = minimize(lambda x:sign*(1+np.dot(x[:3],axes[-1]))/2,
                          [*state,1,4,1.25,10],bounds=bounds,constraints=constraints,
                          method="SLSQP",options={"ftol":1e-11,"maxiter":200})
        assert result.success, result.message
        assert abs(sign*result.fun-out["holdout"][0]["share"][i])<1e-8


def monitor_check(rand):
    state = np.array([rand.uniform(-.4,.4) for _ in range(3)])
    axes = [[1,0,0],[0,.6,.8],[0,-.8,.6],[.3,-.4,.5],[0,1,0]]
    rand.shuffle(axes)
    ratio = 1.25
    k = .8
    rows,levels = [],[]
    for i,axis in enumerate(axes):
        level = rand.uniform(.6,1.4)
        levels.append(level)
        f = (1+np.dot(state,axis))/2
        def counts(value):
            return [int(200*value)-3,int(200*value)+4]
        rows.append(dict(analyzer_quv=axis,synchronous=True,saturated=False,
                         split="fit" if i<4 else "holdout",monitor=counts(level),
                         T=counts(level*f/k),C=counts(level*(1-f)/(ratio*k))))
    out = monitored(source="synthetic monitor",monitor_per_T=[.7,1.1],
                    gain_ratio=ratio,readings=rows)
    assert out["status"]=="not_excluded"

    # Keep each true monitor level explicit and predict both observed
    # counts directly. No elimination of flux, scale, or count intervals.
    def margins(x):
        result = [1-np.dot(x[:3],x[:3])]
        for row,level in zip(rows,x[4:]):
            f = (1+np.dot(x[:3],row["analyzer_quv"]))/2
            for channel,value in (("T",level*f/x[3]),("C",level*(1-f)/(ratio*x[3]))):
                lo,hi = row[channel]
                result.extend([value-lo/200,hi/200-value])
        return result
    bounds = [(-1,1)]*3+[(.7,1.1)]+[tuple(y/200 for y in r["monitor"]) for r in rows[:-1]]
    for i,sign in enumerate([1,-1]):
        result = minimize(lambda x:sign*(1+np.dot(x[:3],axes[-1]))/2,
                          [*state,k,*levels[:-1]],bounds=bounds,
                          constraints=[dict(type="ineq",fun=margins)],
                          method="SLSQP",options={"ftol":1e-11,"maxiter":200})
        assert result.success, result.message
        assert abs(sign*result.fun-out["holdout"][0]["share"][i])<1e-8


if __name__=="__main__":
    rand = Random(903)
    for _ in range(8):
        check(rand)
    print("8 synthetic stationary states, 16 SLSQP endpoints agree within 1e-8")
    for _ in range(8):
        monitor_check(rand)
    print("8 synthetic monitored states, 16 SLSQP endpoints agree within 1e-8")
