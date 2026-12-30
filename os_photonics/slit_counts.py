"""Confidence interval for one preselected real projection of complex amplitudes."""
import json
import sys
from math import fsum, sqrt, log, isfinite

from .complex_gain import _real, _pair
from .count_limits import _mean_interval
from .slit_direction import interval


def project(*, source, channels, alpha, independent_poisson, stationary):
    """Four equal-time balanced phase steps with unitary splitting and known scale."""
    if (not isinstance(source,str) or not source.strip() or independent_poisson is not True
            or stationary is not True or not 1<=len(channels)<=64 or not 1e-12<=_real(alpha)<1):
        raise ValueError("declare a fixed stationary independent Poisson design and risk")
    weights = [complex(*_pair(row["weight"])) for row in channels]
    norm = fsum(map(abs,weights))
    if not isfinite(norm) or not norm:
        raise ValueError("expected a finite, nonzero projection")
    estimates = []
    variance = []
    largest = 0.
    for row,w in zip(channels,weights):
        if set(row)!={"weight","reference","events_per_unit","counts","saturated"}:
            raise ValueError("unexpected phase-count input")
        ref,N = row["reference"],row["events_per_unit"]
        counts = row["counts"]
        if (row["saturated"] is not False or len(counts)!=4 or _real(ref)<=0 or _real(N)<=0
                or any(len(pair)!=2 or any(type(v)!=int or not 0<=v<=10**15 for v in pair)
                       for pair in counts)):
            raise ValueError("expected four unsaturated [plus,minus] counts and positive scale")
        diff = [a-b for a,b in counts]
        scale = 4*ref*N
        if not isfinite(scale) or not scale:
            raise ValueError("unresolved count scale")
        value = complex(diff[0]-diff[2],diff[1]-diff[3])/scale
        estimates.append([value.real,value.imag])
        # Four identical expected two-port sums. Half their total belongs
        # to either quadrature. Use one simultaneous upper bound per channel.
        total = sum(a+b for a,b in counts)
        cap = _mean_interval(total,log(2*len(channels)/alpha))[1]
        v = w/norm/scale
        variance.append(abs(v)**2*cap/2)
        largest = max(largest,abs(v.real),abs(v.imag))
    t = log(4/alpha)
    radius = sqrt(2*fsum(variance)*t)+largest*t/3
    center = fsum(((w/norm)*complex(*y)).real for w,y in zip(weights,estimates))
    if not isfinite(radius+abs(center)):
        raise ArithmeticError("unresolved projection")
    return dict(source=source,alpha=alpha,estimate=center,radius=radius,
                projected=[center-radius,center+radius],amplitudes=estimates)


def infer(*, study, counter, irradiance_W_m2, alpha, independent_poisson, stationary,
          common_phase_deg=0):
    """Carry only a single simultaneous projected error into the force bound."""
    channels,rows = [],[]
    for item in study["readings"]:
        row = dict(item)
        frame = row.pop("frame")
        if "weight" in frame or "observed" in row:
            raise ValueError("expected fixed weights and raw counts only")
        channels.append(dict(frame,weight=row["weight"]))
        rows.append(row)
    stats = project(source=study["source"],channels=channels,alpha=alpha,
                    independent_poisson=independent_poisson,stationary=stationary)
    for row,y in zip(rows,stats["amplitudes"]):
        row["observed"] = y
    measured = dict(study,readings=rows,margin=study["margin"]+stats["radius"])
    result = interval(study=measured,counter=counter,irradiance_W_m2=irradiance_W_m2,
                      common_phase_deg=common_phase_deg)
    return dict(result,counts=stats)


if __name__=="__main__":
    json.dump(infer(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
