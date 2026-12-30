"""Indistinguishable data with opposite film signs, #7 comment 8224500498."""
from math import cos,radians
import numpy as np
from os_photonics.pupil_alias import enclose
from os_photonics.pupil_joint import solve
from pupil_visibility import analyzer,calibration
from pupil_joint import generate,line,oracle,filters,samples


def means(f):
    rates = []
    for k,curve in enumerate(filters):
        t,c = .005*690*.08/532,.005*690*.7/532
        for w,m,q,i,y in samples(16,-1):
            eff = curve[i]*(1-y)+curve[i+1]*y
            t += .995*m*w/532*(eff if k<4 else eff*f(q))
            c += .995*m*w/532*(1-eff if k<4 else eff*(1-f(q)))
        rates.append([t,c])
    for r in (.0,.7,.5):
        rates.append([.995*.0005+.005*r,1])
    return np.array(rates)


def check():
    k = .98*cos(radians(70))
    actual = analyzer(35)
    delta = np.max(abs(means(actual)-means(lambda q:(1+k*q)/2)))
    assert delta<=1e-12
    plus,minus = oracle(16,5)
    assert max(abs(a-b) for a,b in zip((plus,minus),oracle(8,3)))<1e-10
    red = line(690,8)
    assert abs(red-line(690,4))<1e-10
    # The opposite wing arrangements are themselves two source components.
    request = dict(masses=[.995],apparent_q=[k],projection=[0,1],
                   response_W=[[float(minus),float(plus)]],fixed_W=float(.005*red))
    result = enclose(**request)
    truth = [.995*minus+.005*red,.995*((1+k)*minus+(1-k)*plus)/2+.005*red]
    assert result["status"]=="opposite" and truth[0]<-.001 and truth[1]>.001
    assert max(abs(a-b) for a,b in zip(result["residual_W"],truth))<1e-14
    assert enclose(**dict(request,projection=[0,.1]))["status"]=="incompatible"
    assert enclose(**dict(request,projection=[-1,1]))["feasible_projection"]==[[-1,-k],[k,1]]
    assert enclose(**dict(request,apparent_q=[0]))["status"]=="opposite"
    case,share,ratio = generate(np.random.default_rng(7451),"red",actual,.005)
    alignment,_ = calibration(35)
    print(delta,truth,share,ratio,flush=True)
    for options,value in zip((dict(alignment=alignment,visibility=[.975,.985]),{}),truth):
        observed = solve(**case,**options)
        audit = observed["spectrum"]
        print(observed["status"],observed.get("residual_W"),audit["status"],audit.get("holdout"),flush=True)
        assert audit["status"]=="not_excluded"
        if options:
            assert not any(a<=0<=b for a,b in audit["alignment"]["absolute_deg"])
        a,b = observed["residual_W"]
        assert a<=value<=b
        for row,key,x in zip(audit["holdout"],("ratio","share"),(ratio,share)):
            assert row[key][0]<=x<=row[key][1]


if __name__=="__main__":
    check()
