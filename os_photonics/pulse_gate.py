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


def _observer(solver,stack,omega0_rad_fs,domega_rad_fs,spectrum,port,gate_fs,run,offsets=(),monitor=None):
    def request(pair,timing):
        def scale(a):
            return [[x*a[0]-y*a[1],y*a[0]+x*a[1]] for x,y in pair]
        return dict(task="polarpulse",solver=solver,stack=stack,omega0_rad_fs=omega0_rad_fs,
                    domega_rad_fs=domega_rad_fs,amplitudes=[scale(a) for a in spectrum],
                    gates_fs=[gate_fs]+([monitor["gate_fs"]] if monitor is not None else [])+([[a+d for a in gate_fs] for d in offsets] if timing else []))

    def observe(states,timing=False,bins=False):
        out = []
        batch = [request(s,timing or bins) for s in states]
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
            if monitor is not None:
                m = result["incident"]["gates"][1]
                if m["status"]!="integrated":
                    raise ValueError("unresolved incident monitor gate")
                out[-1]["monitor_gate"] = m["energy_J_m"]/incident
            if bins:
                slots = sample["gates"][1:]
                if any(g["status"]=="numerical_failure" for g in slots):
                    raise ValueError("unresolved delayed gate")
                out[-1]["slots"] = [g["energy_J_m"]/incident for g in slots]
                out[-1]["slot_status"] = [g["status"] for g in slots]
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


def _monitor(monitor,checks,gradient):
    axis = monitor["axis"]
    power = monitor["power"]
    reading,error = monitor["reading"],monitor["error"]
    if (len(axis)!=3 or len(power)!=2 or any(type(x) not in (int,float) or
            not isfinite(x) for x in [*axis,*power,reading,error])
            or abs(hypot(*axis)-1)>1e-10 or not 0<=power[1]<=power[0]<=1 or error<0):
        raise ValueError("use a unit Stokes axis, pass/stop powers and absolute error")
    axis = [x/hypot(*axis) for x in axis]
    a,b = [r["monitor_gate"] for r in checks[0]["components"]]
    base = (a+b)*sum(power)/4
    gain = (a-b)*(power[0]-power[1])/4
    details = dict(monitor,axis=axis,input_fractions=[a,b],base=base,gain=gain)
    if abs(reading-base)>abs(gain)+error+1e-11:
        return details,None
    if abs(gain)<1e-12:
        lo,hi = -1.,1.
    else:
        x,y = sorted((reading-base+s*(error+1e-11) for s in (-1,1)))
        lo,hi = max(-1.,min(x/gain,y/gain)),min(1.,max(x/gain,y/gain))
    details["projection"] = [lo,hi]

    def choose(sign):
        cost = [sign*x for x in gradient]
        state = _direction(cost,axis,lo)
        if _dot(state,axis)>hi:
            state = _direction(cost,[-x for x in axis],-hi)
        return state
    return details,[choose(-1),choose(1)]


def orthogonal_pair(*, solver, stack, source, omega0_rad_fs, domega_rad_fs,
                    spectrum, port, gate_fs, delays_fs, monitor=None, run=solve):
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
                         port,gate_fs,run,monitor=monitor)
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
    states = [[-x for x in direction],direction]
    if monitor is not None:
        details,states = _monitor(monitor,checks,gradient)
        result["monitor"] = details
        if states is None:
            return dict(result,status="infeasible")
    ends = observe(states)
    if any(abs(row["throughput"]-total)>1e-10*total for row in checks+ends):
        return result
    for row,state in zip(ends,states):
        if monitor is not None:
            row["reading"] = details["base"]+details["gain"]*_dot(state,details["axis"])
            if abs(row["reading"]-monitor["reading"])>monitor["error"]+2e-10:
                return result
        row["fraction"] = row["gated"]/total
        if abs(row["gated"]-mean-_dot(gradient,state))>1e-9*total:
            return result
    return dict(result,status="computed",minimum=ends[0],maximum=ends[1],
                independent_fraction=mean/total,range=[r["fraction"] for r in ends])


def _median(vectors,weights):
    """Geometric median dual and balanced, feasible primal Stokes vectors."""
    def mean(rows,w=weights):
        return [sum(a*b for a,b in zip(w,col)) for col in zip(*rows)]

    def offset(center):
        return [[x-y for x,y in zip(v,center)] for v in vectors]

    # At a data point its subgradient is a ball of the coincident mass.
    def trial(center):
        rows = offset(center)
        lengths = [hypot(*v) for v in rows]
        mass = sum(w for w,d in zip(weights,lengths) if not d)
        states = [[x/d if d else 0. for x in v] for v,d in zip(rows,lengths)]
        residual = mean(states)
        if mass and hypot(*residual)<=mass:
            states = [v if d else [-x/mass for x in residual] for v,d in zip(states,lengths)]
        else:
            scale = 1+hypot(*residual)
            states = [[(x-y)/scale for x,y in zip(v,residual)] for v in states]
        dual = _dot(weights,lengths)
        inner = sum(w*_dot(v,s) for w,v,s in zip(weights,rows,states))
        return dual,inner,states

    best = min((trial(v) for v in vectors),key=lambda r:r[0])
    center = mean(vectors)
    for _ in range(1024):
        if best[0]-best[1]<=1e-12:
            break
        value = trial(center)
        best = (min(best[0],value[0]),*max((value,best),key=lambda r:r[1])[1:])
        distances = [hypot(*v) for v in offset(center)]
        # Regularize only the iteration. Both bounds use original distances.
        factors = [w/max(d,1e-14) for d,w in zip(distances,weights)]
        center = mean(vectors,[x/sum(factors) for x in factors])
    return best


def delay_marginals(*, solver, stack, source, omega0_rad_fs, domega_rad_fs,
                    spectrum, port, gate_fs, delays_fs, weights, run=solve):
    """Known incident energy histogram and zero net Stokes polarization."""
    _validate(source,port,spectrum)
    if (not 1<=len(weights)<=64 or len(delays_fs)!=len(weights) or
            any(type(x) not in (int,float) or not isfinite(x) for x in [*weights,*delays_fs])
            or min(weights)<=0 or abs(sum(weights)-1)>1e-10):
        raise ValueError("supply 1–64 finite pulse delays with positive weights summing to one")
    weights = [w/sum(weights) for w in weights]
    shifts = [-t for t in delays_fs]
    probe = _observer(solver,stack,omega0_rad_fs,domega_rad_fs,spectrum,
                      port,gate_fs,run,shifts)
    checks = probe([_jones(s) for s in ([1,0,0],[-1,0,0],[0,1,0],[0,0,1])],bins=True)
    total = (checks[0]["throughput"]+checks[1]["throughput"])/2
    result = dict(source=source,port=port,gate_fs=gate_fs,delays_fs=delays_fs,
                  weights=weights,throughput=total,basis_checks=checks,status="unresolved")
    if total<1e-7:
        return result
    mean = 0.
    gradients = []
    for w,(p,s,u,v) in zip(weights,zip(*(r["slots"] for r in checks))):
        base = (p+s)/2
        mean += w*base
        gradients.append([(p-s)/2,u-base,v-base])
    dual,inner,states = _median(gradients,weights)
    residual = hypot(*[_dot(weights,col) for col in zip(*states)])
    if residual>1e-11 or max(hypot(*s) for s in states)>1+1e-11:
        return result
    return dict(result,status="bounded",independent_fraction=mean/total,
                outer=[max(0.,(mean-dual)/total-1e-10),min(1.,(mean+dual)/total+1e-10)],
                attained=[(mean-inner)/total,(mean+inner)/total],
                upper_stokes=states,balance_error=residual)


if __name__=="__main__":
    import json
    import sys
    query = json.load(sys.stdin)
    method = delay_marginals if "weights" in query else (orthogonal_pair if "delays_fs" in query else bounds)
    print(json.dumps(method(**query),allow_nan=False))
