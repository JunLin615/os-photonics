"""Confidence interval for one preselected real projection of complex amplitudes."""
import json
import sys
from math import atan2, cos, fsum, sqrt, log, isfinite, radians, sin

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


def _range(real,imag,angle,gain):
    # Re(exp(i phi)*(x+iy)) for every corner of a rectangle. Interior
    # stationary points are maxima aligned with the corner or its negative.
    values = []
    for x in real:
        for y in imag:
            for t in (-angle,angle):
                values.append(x*cos(t)-y*sin(t))
            for sign in (-1,1):
                if abs(atan2(-sign*y,sign*x))<=angle:
                    values.append(sign*abs(complex(x,y)))
    quotients = [v/g for v in values for g in (1-gain,1+gain)]
    return min(quotients),max(quotients)


def calibrated(*, calibration, channels, alpha, **settings):
    """Each named block has a common effective amplitude scale and reference phase."""
    if (set(calibration)!={"labels","mean_gain_error","reference_zero_deg"}
            or not 0<=_real(calibration["mean_gain_error"])<1
            or not 0<=_real(calibration["reference_zero_deg"])<=180
            or not 1<=len(channels)<=64 or not 1e-12<=_real(alpha)<1):
        raise ValueError("invalid gain, phase, channel count or risk")
    labels = calibration["labels"]
    if (not isinstance(labels,list) or len(labels)!=len(channels)
            or any(not isinstance(label,str) or not label.strip() for label in labels)):
        raise ValueError("assign each channel a calibration label")
    parts = {}
    for i,label in enumerate(labels):
        parts.setdefault(label,[]).append(i)
    norms = [abs(complex(*_pair(row["weight"]))) for row in channels]
    total = fsum(norms)
    if not total or not isfinite(total):
        raise ValueError("expected nonzero projection")
    estimates = [None]*len(channels)
    low = high = 0.
    details = {}
    for label,indices in parts.items():
        rows = [channels[i] for i in indices]
        fraction = fsum(norms[i] for i in indices)/total
        if not fraction:
            raise ValueError("omit calibration blocks with only zero weights")
        risk = alpha/(2*len(parts))
        x = project(**settings,channels=rows,alpha=risk)
        rotated = [dict(r,weight=[r["weight"][1],-r["weight"][0]]) for r in rows]
        y = project(**settings,channels=rotated,alpha=risk)
        lo,hi = _range(x["projected"],y["projected"],radians(calibration["reference_zero_deg"]),
                       calibration["mean_gain_error"])
        details[label] = dict(fraction=fraction,real=x["projected"],imag=y["projected"],
                              corrected=[lo,hi])
        low += fraction*lo
        high += fraction*hi
        for i,v in zip(indices,x["amplitudes"]):
            estimates[i] = v
    center = fsum(((complex(*r["weight"])/total)*complex(*v)).real
                  for r,v in zip(channels,estimates))
    if not all(map(isfinite,(low,high,center))):
        raise ArithmeticError("unresolved calibration")
    return dict(source=settings["source"],alpha=alpha,estimate=center,projected=[low,high],
                radius=max(center-low,high-center),amplitudes=estimates,blocks=details)


def infer(*, study, counter, irradiance_W_m2, alpha, independent_poisson, stationary,
          common_phase_deg=0, common_amplitude_error=0, calibration=None):
    """Carry only a single simultaneous projected error into the force bound."""
    channels,rows = [],[]
    for item in study["readings"]:
        row = dict(item)
        frame = row.pop("frame")
        if "weight" in frame or "observed" in row:
            raise ValueError("expected fixed weights and raw counts only")
        channels.append(dict(frame,weight=row["weight"]))
        rows.append(row)
    settings = dict(source=study["source"],channels=channels,alpha=alpha,
                    independent_poisson=independent_poisson,stationary=stationary)
    stats = project(**settings) if calibration is None else calibrated(**settings,calibration=calibration)
    for row,y in zip(rows,stats["amplitudes"]):
        row["observed"] = y
    measured = dict(study,readings=rows,margin=study["margin"]+stats["radius"])
    result = interval(study=measured,counter=counter,irradiance_W_m2=irradiance_W_m2,
                      common_phase_deg=common_phase_deg,common_amplitude_error=common_amplitude_error)
    return dict(result,counts=stats)


if __name__=="__main__":
    json.dump(infer(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
