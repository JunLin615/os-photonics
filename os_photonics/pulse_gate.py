"""Bound a pulse gate fraction over fixed Jones inputs at a throughput floor."""
from math import isfinite, sqrt, hypot, sin, pi

from . import solve


def _dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _direction(cost,axis,cut):
    """Maximize cost·s over unit s with axis·s >= cut."""
    norm = hypot(*cost)
    if not norm:
        return axis
    state = [v/norm for v in cost]
    if _dot(axis,state)>=cut:
        return state
    z = _dot(axis,cost)
    tangent = [x-z*y for x,y in zip(cost,axis)]
    # Reproject to remove cancellation error near a parallel cost.
    drift = _dot(tangent,axis)
    tangent = [x-drift*y for x,y in zip(tangent,axis)]
    if hypot(*tangent)<1e-13*norm:
        j = min(range(3),key=lambda i:abs(axis[i]))
        tangent = [int(i==j)-axis[j]*a for i,a in enumerate(axis)]
    length = sqrt(max(0.,1-cut*cut))/hypot(*tangent)
    return [cut*x+length*y for x,y in zip(axis,tangent)]


def _jones(s):
    q,u,v = s
    if q>=0:
        a = sqrt((1+q)/2)
        return [[a,0],[u/(2*a),-v/(2*a)]]
    b = sqrt((1-q)/2)
    return [[u/(2*b),v/(2*b)],[b,0]]


def _clock(sample,period,offsets):
    energy = sample["energy_J_m"]
    gates = sample["gates"][1:]
    if energy<=0 or any(g["status"]!="integrated" for g in gates):
        return dict(status="unresolved")
    a,b = sample["gates"][0]["range_fs"]
    width = (b-a)/period
    rows = [[complex(*z) for z in pair] for pair in sample["spectrum"]]
    curvature = 0.
    for d in range(1,len(rows)):
        lag = sum(x*y.conjugate() for p,q in zip(rows[d:],rows)
                  for x,y in zip(p,q))/energy
        curvature += 2*abs(lag)*abs(sin(pi*d*width))/(pi*d)*(2*pi*d/period)**2
    step = max(y-x for x,y in zip(offsets,offsets[1:]))
    pad = curvature*step**2/8 + 1e-11
    values = [g["energy_J_m"]/energy for g in gates]
    return dict(status="computed",offsets_fs=offsets,fractions=values,
                curvature_per_fs2=curvature,padding=pad,
                outer=[max(0.,min(values)-pad),min(1.,max(values)+pad)])


def _observer(solver,stack,omega0_rad_fs,domega_rad_fs,spectrum,port,gate_fs,run,offsets=()):
    def request(pair,timing):
        def scale(a):
            return [[x*a[0]-y*a[1],y*a[0]+x*a[1]] for x,y in pair]
        return dict(task="polarpulse",solver=solver,stack=stack,omega0_rad_fs=omega0_rad_fs,
                    domega_rad_fs=domega_rad_fs,amplitudes=[scale(a) for a in spectrum],
                    gates_fs=[gate_fs]+([[a+d for a in gate_fs] for d in offsets] if timing else []))

    def observe(states,timing=False):
        out = []
        batch = [request(s,timing) for s in states]
        for record in run(batch):
            result = record["result"]
            sample = result[port]
            if sample is None:
                raise ValueError("no propagating observation on selected side")
            incident = result["incident"]["energy_J_m"]
            gate = sample["gates"][0]
            if incident<=0 or gate["status"]=="numerical_failure":
                raise ValueError("unresolved pulse or gate")
            out.append(dict(throughput=sample["energy_J_m"]/incident,
                            gated=gate["energy_J_m"]/incident,gate_status=gate["status"],
                            warnings=result["warnings"],time_edge=sample["time_edge"],
                            frequency_edge=sample["frequency_edge"]))
            if timing and offsets:
                out[-1]["trigger"] = _clock(sample,result["period_fs"],offsets)
        return out

    return observe


def _validate(source,port,spectrum):
    if (not isinstance(source,str) or not source.strip() or port not in ("reflected","transmitted")
            or not 3<=len(spectrum)<=256 or any(len(a)!=2 or not all(type(x) in (int,float)
            and isfinite(x) for x in a) for a in spectrum)):
        raise ValueError("specify a sourced coherent spectrum and port")


def bounds(*, solver, stack, source, omega0_rad_fs, domega_rad_fs, spectrum,
           port, gate_fs, minimum_throughput, trigger_fs=None, intervals=32, run=solve):
    """A common complex spectral envelope and a frequency-independent spinor."""
    floor = minimum_throughput
    _validate(source,port,spectrum)
    if type(floor) not in (int,float) or not 1e-7<=floor<=1:
        raise ValueError("use a positive throughput floor between 1e-7 and 1")
    offsets = []
    if trigger_fs is not None:
        if (type(trigger_fs) not in (float,int) or not isfinite(trigger_fs)
                or trigger_fs<=0 or type(intervals)!=int or not 1<=intervals<=254):
            raise ValueError("use a positive trigger half range in fs and 1–254 intervals")
        offsets = [trigger_fs*(2*i/intervals-1) for i in range(intervals+1)]

    observe = _observer(solver,stack,omega0_rad_fs,domega_rad_fs,spectrum,
                        port,gate_fs,run,offsets)
    data = observe([_jones(s) for s in ([1,0,0],[-1,0,0],[0,1,0],[0,0,1])])
    def affine(key):
        p,s,u,v = [row[key] for row in data]
        mean = (p+s)/2
        return mean,[(p-s)/2,u-mean,v-mean]
    a,t = affine("throughput")
    b,g = affine("gated")
    scale = hypot(*t)
    common = dict(source=source,port=port,gate_fs=gate_fs,minimum_throughput=floor,
                  throughput_range=[a-scale,a+scale],basis_checks=data)
    if a+scale<floor-1e-12:
        return dict(common,status="infeasible")
    if a+scale<floor or (scale<1e-13 and a-scale<floor):
        return dict(common,status="unresolved")
    axis = [x/scale for x in t] if scale else [1.,0.,0.]
    cut = max(-1.,min(1.,(floor-a)/scale)) if scale else -1.

    def endpoint(sign):
        lo,hi = 0.,1.
        for _ in range(48):
            target = (lo+hi)/2
            cost = [sign*(x-target*y) for x,y in zip(g,t)]
            s = _direction(cost,axis,cut)
            if b-target*a+sign*_dot(cost,s)>0:
                lo = target
            else:
                hi = target
        return (lo+hi)/2,_jones(s)
    trials = [endpoint(-1),endpoint(1)]
    rows = observe([j for _,j in trials],timing=True)
    for (estimate,jones),record in zip(trials,rows):
        if record["throughput"]<floor-1e-11:
            return dict(common,status="unresolved")
        fraction = record["gated"]/record["throughput"]
        if abs(fraction-estimate)>1e-9:
            return dict(common,status="unresolved")
        record.update(jones=jones,fraction=fraction)
    return dict(common,status="computed",minimum=rows[0],maximum=rows[1],
                range=[r["fraction"] for r in rows])


def orthogonal_pair(*, solver, stack, source, omega0_rad_fs, domega_rad_fs,
                    spectrum, port, gate_fs, delays_fs, run=solve):
    """Equal incoherent weights, common envelope, antipodal Stokes states."""
    from cmath import exp

    _validate(source,port,spectrum)
    if len(delays_fs)!=2 or any(type(x) not in (float,int) or not isfinite(x)
                                for x in delays_fs):
        raise ValueError("supply both pulse delays in fs")
    def launch(delay):
        shifted = []
        for k,a in enumerate(spectrum):
            z = complex(*a)*exp(1j*(k-len(spectrum)//2)*domega_rad_fs*delay)
            shifted.append([z.real,z.imag])
        return _observer(solver,stack,omega0_rad_fs,domega_rad_fs,shifted,
                         port,gate_fs,run)
    one,two = map(launch,delays_fs)
    def observe(states):
        first = [_jones(s) for s in states]
        second = [_jones([-x for x in s]) for s in states]
        return [dict(throughput=(x["throughput"]+y["throughput"])/2,
                     gated=(x["gated"]+y["gated"])/2,components=[x,y],jones=[p,q])
                for x,y,p,q in zip(one(first),two(second),first,second)]
    checks = observe(([1,0,0],[-1,0,0],[0,1,0],[0,0,1]))
    total = sum(r["throughput"] for r in checks)/4
    result = dict(source=source,port=port,gate_fs=gate_fs,delays_fs=delays_fs,
                  throughput=total,basis_checks=checks,status="unresolved")
    if total<1e-7:
        return result
    p,s,u,v = [row["gated"] for row in checks]
    mean = (p+s)/2
    gradient = [(p-s)/2,u-mean,v-mean]
    radius = hypot(*gradient)
    direction = [x/radius for x in gradient] if radius else [1.,0.,0.]
    ends = observe([[-x for x in direction],direction])
    if any(abs(row["throughput"]-total)>1e-10*total for row in checks+ends):
        return result
    for row,sign in zip(ends,(-1,1)):
        row["fraction"] = row["gated"]/total
        if abs(row["gated"]-mean-sign*radius)>1e-9*total:
            return result
    return dict(result,status="computed",minimum=ends[0],maximum=ends[1],
                independent_fraction=mean/total,range=[r["fraction"] for r in ends])


if __name__=="__main__":
    import json
    import sys
    query = json.load(sys.stdin)
    method = orthogonal_pair if "delays_fs" in query else bounds
    print(json.dumps(method(**query),allow_nan=False))
