"""Simultaneous raw Poisson compatibility for a fixed coherent acquisition."""
from cmath import exp
from math import log,radians,sqrt,isfinite,fsum
import json
import sys
from .complex_gain import _pair,_real
from .count_limits import _mean_interval,_deviance


def _frame(frame,field,steps_deg,dark,gains):
    if (set(frame)!={"reference","events_per_unit","counts","saturated"}
            or frame["saturated"] is not False or _real(frame["events_per_unit"])<=0
            or _real(frame["reference"])<=0 or len(frame["counts"])!=4 or len(steps_deg)!=4
            or len(dark)!=2 or len(gains)!=2 or any(_real(x)<0 for x in dark)
            or any(_real(x)<=0 for x in gains)):
        raise ValueError("expected four unsaturated steps with calibrated port parameters")
    value = complex(*_pair(field))
    for j,(angle,pair) in enumerate(zip(steps_deg,frame["counts"])):
        if len(pair)!=2:
            raise ValueError("expected two count ports per phase step")
        ref = frame["reference"]*exp(1j*radians(float(_real(angle))))
        for k,sign in enumerate((1,-1)):
            mean = frame["events_per_unit"]*gains[k]*abs(value+sign*ref)**2/2+dark[k]
            yield (j,k,pair[k],mean)


def check(*,source,alpha,frames,auxiliary,fixed,poisson):
    """All supplied field predictions, gains, backgrounds and means must be fixed."""
    if (not isinstance(source,str) or not source.strip() or not 1e-12<=_real(alpha)<1
            or not isinstance(frames,dict) or not frames or not isinstance(auxiliary,dict)
            or set(frames)&set(auxiliary)
            or any(not isinstance(k,str) or not k.strip() for k in [*frames,*auxiliary])):
        raise ValueError("expected labeled disjoint frames, auxiliary bins and risk")
    if fixed is not True or poisson is not True:
        return dict(status="unresolved",reason="require preselected Poisson means")
    groups = {k:list(_frame(**v)) for k,v in frames.items()}
    for key,v in auxiliary.items():
        if set(v)!={"count","mean"}:
            raise ValueError("expected auxiliary count and calibrated mean")
        groups[key] = [(None,None,v["count"],v["mean"])]
    bins = sum(map(len,groups.values()))
    limit = log(2*bins/alpha)
    rejected = []
    deviance = []
    maximum = 0.
    impossible = False
    for key,rows in groups.items():
        for step,port,count,mean in rows:
            if type(count)!=int or not 0<=count<=10**15 or _real(mean)<0:
                raise ValueError("invalid raw count or prediction")
            lo,hi = _mean_interval(count,limit)
            if (mean==0 and count) or not lo<=mean<=hi:
                rejected.append(dict(name=key,step=step,port=port,count=count,
                                     mean=mean,interval=[lo,hi]))
            if mean==0 and count>0:
                impossible = True
            elif mean:
                maximum = max(maximum,abs(count-mean)/sqrt(mean))
                deviance.append(2*_deviance(count,mean))
    score = fsum(deviance)
    return dict(source=source,alpha=alpha,bins=bins,rejected=rejected,
                status="incompatible" if rejected else "not_excluded",
                deviance=None if impossible or not isfinite(score) else score,
                max_standardized=None if impossible or not isfinite(maximum) else maximum)


if __name__=="__main__":
    json.dump(check(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
