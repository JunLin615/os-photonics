"""Discrete narrowband cavity, exact one-slot propagation in each direction."""
from cmath import exp
from math import fsum, isfinite


def evolve(*, source, clock, wavelength_nm, basis, sections, one_way_s,
           incident, phase_rad, window_s, initial="empty", run=None):
    """Incident slot phasors in sqrt(W/m), specified round-trip phase at rear.

    At each boundary the two incoming gap waves have crossed the gap
    during the preceding slot. Both outgoing gap waves arrive next slot.
    """
    if not (all(isinstance(x,str) and x.strip() for x in (source,clock))
            and len(sections)==2 and isfinite(one_way_s) and one_way_s>0 and
            1<=len(incident)==len(phase_rad)<=65536 and
            all(len(v)==2 and all(isfinite(x) for x in v) for v in incident)
            and all(isfinite(v) and abs(v)<=1e8 for v in phase_rad)
            and initial in ("empty","equilibrium")):
        raise ValueError("expected labeled slots, source amplitudes and rear phases")
    if run is None:
        from . import solve as run
    dt = one_way_s
    start,end = window_s
    if not 0<=start<end<=len(incident)*dt:
        raise ValueError("shutter outside supplied history")
    rows = run([dict(task="ports",wavelength_nm=wavelength_nm,basis=basis,
                     sections=[s],tolerance=1e-11) for s in sections])
    if not all(row["result"]["passive"] for row in rows):
        raise ValueError("passive sections required")
    front,rear = [[complex(*z) for line in row["result"]["S"] for z in line] for row in rows]
    r,t_reverse,t,r_back = front
    load,_,out,_ = rear
    def pair(z):
        return [z.real,z.imag]
    def power(z):
        return z.real*z.real+z.imag*z.imag
    x = y = 0j
    if initial=="equilibrium":
        feedback = load*exp(1j*phase_rad[0])
        if abs(feedback*r_back)>=1-1e-10:
            raise ValueError("unresolved steady prehistory")
        x = t*complex(*incident[0])/(1-feedback*r_back)
        y = feedback*x
    stored = [dt*(power(x)+power(y))]
    records = []
    for i,(drive,phi) in enumerate(zip(incident,phase_rad)):
        p = complex(*drive)
        z = exp(.5j*phi)
        left = r*p+t_reverse*y
        right = out*z*x
        forward = t*p+r_back*y
        backward = load*z*z*x
        losses = [power(p)+power(y)-power(left)-power(forward),
                  power(x)-power(right)-power(backward)]
        overlap = max(0.,min(end,(i+1)*dt)-max(start,i*dt))
        records.append(dict(left=pair(left),right=pair(right),
                            incident_W_m=power(p),reflected_W_m=power(left),
                            transmitted_W_m=power(right),deficit_W_m=losses,
                            overlap_s=overlap))
        x,y = forward,backward
        stored.append(dt*(power(x)+power(y)))
    def energy(key):
        return dt*fsum(r[key] for r in records)
    win = fsum(r["overlap_s"]*r["transmitted_W_m"] for r in records)
    incoming = energy("incident_W_m")
    reflected = energy("reflected_W_m")
    transmitted = energy("transmitted_W_m")
    missing = [dt*fsum(r["deficit_W_m"][j] for r in records) for j in (0,1)]
    balance = fsum([incoming,stored[0],-stored[-1],-reflected,-transmitted,*(-x for x in missing)])
    if not all(isfinite(v) for v in [*stored,win,balance]):
        raise ValueError("unresolved energy scale")
    return dict(source=source,clock=clock,basis=basis,wavelength_nm=wavelength_nm,
                sections=sections,one_way_s=dt,initial=initial,phase_rad=phase_rad,
                window_s=window_s,window_transmitted_J_m=win,stored_J_m=stored,
                incident_J_m=incoming,reflected_J_m=reflected,transmitted_J_m=transmitted,
                deficit_J_m=missing,balance_J_m=balance,slots=records)
