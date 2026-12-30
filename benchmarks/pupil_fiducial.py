"""Calibrate an otherwise aliased pilot translation, #7 comment 8227499973."""
import json
import sys
import numpy as np
from pupil_registration import solve,frame,widths,direct
from fractions import Fraction as F


def reference(s,level,seed,error):
    rng = np.random.default_rng(seed)
    frames = []
    for key,f in (("clear",1),("edge",.5+s/400)):
        a,b,c,d = map(int,rng.poisson([1.2*level*f+3,level+1,300,100]))
        frames.append(dict(id="f"+key,pattern=key,count=a,reference_count=b,
                           signal_dark=dict(count=c,duration_ratio=100),
                           reference_dark=dict(count=d,duration_ratio=100),stable_background=True))
    return dict(source="synthetic independent fiducial",kind="synthetic",alpha=.01,frames=frames,
                width_u=.0004,zero_u=[-error/1e6,error/1e6],same_translation=True,
                linear_poisson=True,simultaneous=True,shared_ratio=True,unsaturated=True,unit_ratio=[.8,1.6])


def test(result,s,low,error):
    def raw(row):
        a,b = row["signal"]["net"]
        u,v = row["reference"]["net"]
        return a/v,b/u
    clear,edge = result["fiducial"]["counts"]["rows"]
    a,b = raw(clear)
    c,d = raw(edge)
    if max(a,c/(.5+(s+error)/400))>min(b,d/(.5+(s-error)/400)):
        return False
    rows = result["counts"]["rows"]
    a,b = raw(rows[0])
    for k,row in zip(widths,rows[1:]):
        x,y = raw(row)
        keep = direct(k,s,low)
        delta = .005+max(k,1000-k)/k/510
        a = max(a,x/min(1,keep+delta))
        if keep>delta:
            b = min(b,y/(keep-delta))
    return a<=b


def study():
    rng = np.random.default_rng(9901)
    samples = [frame(rng,"clear",None,1)]
    for k in widths:
        assert direct(k,-25,True)==direct(k,25,False)
        samples.append(frame(rng,str(k),k,direct(k,-25,True)))
    return dict(source="synthetic alias",kind="synthetic",period_u=.001,
                blocked_u=.00005,shift_u=[-.0001,.0001],unit_ratio=[.8,1.6],
                frames=samples,weight_error=1/510,chromatic_error=.005,linear_poisson=True,
                simultaneous=True,shared_ratio=True,unsaturated=True,alpha=.01)


if __name__=="__main__":
    case = study()
    assert len(solve(**case)["compatible"])==2
    for i,(name,s) in enumerate((("low",-25),("high",25))):
        for level in (10000,1000000):
            for error in (0,10,25):
                req = dict(case,fiducial=reference(s,level,9902+i,error))
                if "--export" in sys.argv:
                    print(json.dumps(req))
                    raise SystemExit
                result = solve(**req)
                assert result["combined_risk"]==.02 and name in result["compatible"]
                l,h = map(F,result["fiducial"]["shift_exact"])
                assert l<=F(s,1000000)<=h
                for key,cells in result["cells"].items():
                    for x in np.linspace(-100,100,4001):
                        actual = any(a<=x/1e6<=b for a,b in (cell["shift_u"] for cell in cells))
                        assert actual==test(result,x,key=="low",error)
                print(name,level,error,result["compatible"],result["geometric_alias"],
                      [round(1e6*float(x),4) for x in (l,h)],flush=True)
