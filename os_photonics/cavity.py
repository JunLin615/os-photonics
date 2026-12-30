"""Piecewise coherent drive of a lossless single-mode delay cavity."""
import cmath
import json
import math
import sys


def _sum_power(state, blocks, drive, r, t, z, u):
    # One tick maps returning b to A b+B. Each outgoing amplitude is
    # p b+q. Store |p b+q|² as h|b|²+2 Re(j b)+k.
    a, b = z*r, z*t*drive
    def form(p,q):
        return abs(p)**2,p*q.conjugate(),abs(q)**2
    forms = [form(t,-r*drive),form(u*r,u*t*drive)]
    totals = [0.,0.]
    while blocks:
        if blocks & 1:
            for i,(h,j,k) in enumerate(forms):
                totals[i] += h*abs(state)**2+2*(j*state).real+k
            state = a*state+b
        blocks >>= 1
        if blocks:
            # Append a second identical block starting at a*state+b.
            forms = [(h*(1+abs(a)**2), j+(h*b.conjugate()+j)*a,
                      2*k+h*abs(b)**2+2*(j*b).real) for h,j,k in forms]
            a,b = a*a,(1+a)*b
    return state,totals


def simulate(*,source,power_T,round_trip_s,detuning_rad,segments):
    """Return energies on the retarded clock and the complete free decay."""
    x,y = power_T
    dt = round_trip_s
    if (not isinstance(source,str) or not source.strip() or not 0<x<=1 or not 0<y<=1
            or not 0<dt<math.inf or not abs(detuning_rad)<=math.pi
            or not 1<=len(segments)<=512):
        raise ValueError("require labeled lossless mirrors, finite clock and principal detuning")
    r,t,u = math.sqrt(1-x),math.sqrt(x),math.sqrt(y)
    z = math.sqrt(1-y)*cmath.exp(1j*detuning_rad)
    g = z*r
    if 1-abs(g)<1e-9:
        raise ValueError("round-trip loss unresolved")
    state = 0j
    start = 0
    rows = []
    total = 0.
    outgoing = 0.
    for segment in segments:
        n = segment["ticks"]
        v = complex(*segment["drive_sqrt_W_m"])
        if type(n) is not int or not 1<=n<=10**12 or not math.isfinite(abs(v)):
            raise ValueError("expected positive integer ticks and finite complex drive")
        initial = abs(state)**2*dt
        state,(back,through) = _sum_power(state,n,v,r,t,z,u)
        inc = abs(v)**2*n*dt
        total += inc
        after = abs(state)**2*dt
        back *= dt
        through *= dt
        error = inc+initial-after-back-through
        if (not math.isfinite(total+abs(error)) or
                max(abs(error),-back,-through)>2e-6*(inc+initial)):
            raise ValueError("unresolved energy balance")
        rows.append(dict(start_tick=start,ticks=n,incident_J_m=inc,
                         reflected_J_m=max(0.,back),transmitted_J_m=max(0.,through),
                         return_J_m=after,balance_error_J_m=error,
                         return_sqrt_W_m=[state.real,state.imag]))
        outgoing += max(0.,back)+max(0.,through)
        start += n
    # No further drive. Split the remaining packets by escape probability.
    tail = dict(reflected_J_m=after*x/(x+(1-x)*y),
                transmitted_J_m=after*(1-x)*y/(x+(1-x)*y))
    return dict(source=source,round_trip_s=dt,transmission_delay_s=dt/2,
                segments=rows,decay=tail,incident_J_m=total,
                balance_error_J_m=total-outgoing-sum(tail.values()),
                steady_T=x*y/abs(1-g)**2)


if __name__=="__main__":
    print(json.dumps(simulate(**json.load(sys.stdin)),allow_nan=False))
