"""One fresh analyzer command after #1125, issue #7 comment 8224641469."""
from copy import deepcopy
from math import cos,radians
import numpy as np
from os_photonics.analyzer_axis import compare
from os_photonics.pupil_design import classify,design
from os_photonics.pupil_joint import solve
from pupil_visibility import analyzer,calibration
from pupil_joint import generate,filters,samples,draw


def weighted(k,n):
    m,q = [],[]
    curve = filters[k]
    for w,p,s,i,y in samples(n,-1):
        m.append(1e7*.995*p*w/532*(curve[i]*(1-y)+curve[i+1]*y))
        q.append(s)
    return np.array(m),np.array(q)


def inputs(arcs):
    settings = []
    outside = .005*690/532*1e7
    for k in (5,6):
        m,q = weighted(k,8)
        Q = float(q@m/m.sum())
        common = dict(core_count=float(m.sum()),extra_T=[300+outside*.08*x for x in (.99,1.01)],
                      extra_C=[500+outside*.7*x for x in (.99,1.01)])
        settings.append(dict(id=str(k),hypotheses=[
            dict(common,q_u=[Q,0],roll_deg=arcs,visibility=[.975,.985]),
            dict(common,q_u=[.98*cos(radians(70))*Q,0],roll_deg=[[0,0]],visibility=[1,1])]))
    return dict(settings=settings,axes=[[1,0],[0,1],[.6,.8],[.6,-.8],[.8,.6],[.8,-.6]],risk=.01)


def rates(k,axis,roll,contrast,alternative):
    m,q = weighted(k,16)
    if alternative:
        q *= .98*cos(radians(70))
    phi = np.arctan2(axis[1],axis[0])/2 + np.radians(roll)
    plus = ((1+contrast)*np.cos(phi)**2+(1-contrast)*np.sin(phi)**2)/2
    t = (m*(1+q)/2).sum()*plus+(m*(1-q)/2).sum()*(1-plus)
    return t,m.sum()-t


def verify(report,arcs):
    worst = 0
    for row in report["trials"]:
        for index,(low,high) in enumerate(row["bands"]):
            angles = np.concatenate([np.linspace(a,b,1001) for a,b in arcs]) if not index else [0]
            values = []
            for contrast in ([1] if index else [.975,.985]):
                t,c = rates(int(row["id"]),row["axis"],angles,contrast,index)
                for left,right in ((.99,1.01),(1.01,.99)):
                    a = t+300+1e7*.005*690/532*.08*left
                    b = c+500+1e7*.005*690/532*.7*right
                    values.extend(a/(a+b))
            assert low<=min(values)+1e-10 and max(values)<=high+1e-10
            worst = max(worst,min(values)-low,high-max(values))
    assert worst<=1e-5
    print("Largest sample slack",worst)


if __name__=="__main__":
    alignment,_ = calibration(35)
    arcs = compare(**alignment)["absolute_deg"]
    request = inputs(arcs)
    report = design(**request)
    best = report["selected"]
    print(best,flush=True)
    verify(report,arcs)
    assert best["gap"]>=.05
    k,axis = int(best["id"]),best["axis"]
    cmd = dict(setting_id=str(k),axis=axis)
    assert classify(**request,**cmd,T=0,C=0)["status"]=="unresolved"
    assert design(**dict(request,axes=[[1,0]]))["status"]=="unresolved"
    case,_,_ = generate(np.random.default_rng(7451),"red",analyzer(35),.005)
    rng = np.random.default_rng(7461)
    for index,(angle,visibility) in enumerate(((35,.98),(0,1))):
        t,c = rates(k,axis,angle,visibility,index)
        row = draw(rng,"new",t/1e7+.005*690/532*.08,c/1e7+.005*690/532*.7)
        result = classify(**request,**cmd,T=row["T"],C=row["C"])
        print(index,row,result.get("index"),flush=True)
        assert result["index"]==index
        if not index:
            frames = case["spectrometer"]["frames"]
            additional = deepcopy(frames[k])
            additional.update(row,split="fit",analyzer_quv=[*axis,0])
            frames.insert(-1,additional)
    for options in (dict(alignment=alignment,visibility=[.975,.985]),{}):
        result = solve(**case,**options)
        print("Augmented fit",result["status"],result["spectrum"]["status"],result.get("residual_W"),flush=True)
