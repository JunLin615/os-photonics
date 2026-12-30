"""Matched ±1 order pair in a periodic TE pulse, at the output plane."""
from math import atan2, cos, hypot, isfinite, pi, sin
from cmath import exp


def gates(plus, minus, *, period_nm, omega0_rad_fs, domega_rad_fs,
          delay_fs, gates_fs, source, run=None):
    """Complex spectra in sqrt(J/m), positive delay on +1, centered comb."""
    if run is None:
        from . import solve as run
    if not (isinstance(source,str) and source.strip() and
            2<=len(plus)==len(minus)<=2048 and isfinite(period_nm) and period_nm>0
            and isfinite(delay_fs) and gates_fs):
        raise ValueError("expected sourced ±1 spectra, period, delay and gates")
    amps = []
    for k,(p,m) in enumerate(zip(plus,minus)):
        phase = (omega0_rad_fs+(k-len(plus)//2)*domega_rad_fs)*delay_fs
        if not abs(phase)<1e8:
            raise ValueError("unresolved relative phase")
        z = p*exp(1j*phase)
        amps.append([[z.real,z.imag],[m.real,m.imag]])
    # Reuse the two-channel gate integral. Its incident x and y slots
    # represent diffraction orders here, both with the same polarization.
    packet, = run([dict(task="polarpulse",solver="anisotropic",
                        stack=dict(substrate_n=1,layers=[]),amplitudes=amps,
                        omega0_rad_fs=omega0_rad_fs,domega_rad_fs=domega_rad_fs,
                        gates_fs=gates_fs)])
    data = packet["result"]["incident"]
    rows = []
    for g in data["gates"]:
        i,_,u,v = g["stokes_J_m"]
        beat = hypot(u,v)
        row = dict(range_fs=g["range_fs"],pair_J_m=i,coefficients_J_m=[i/2,u/2,-v/2])
        if g["status"]!="integrated" or beat>i*(1+1e-12):
            row.update(status="unresolved")
        elif beat<=1e-12*data["energy_J_m"]:
            row.update(status="flat_or_unresolved")
        else:
            x = ((pi-atan2(v,u))/(4*pi)%.5)*period_nm
            row.update(minimum_x_nm=x,minimum_J_m=max(0.,(i-beat)/2),maximum_J_m=(i+beat)/2,
                       status="cancellation_limited" if i-beat<=1e-12*data["energy_J_m"] else "resolved")
        rows.append(row)
    return dict(source=source,period_nm=period_nm,delay_fs=delay_fs,gates=rows,
                omega0_rad_fs=omega0_rad_fs,domega_rad_fs=domega_rad_fs,
                pair_J_m=data["energy_J_m"])


def complementary(packet, index, x_nm):
    """Even and odd combiner energies at a fixed transverse coordinate."""
    r = packet["gates"][index]
    if r["status"]=="unresolved":
        return dict(status="unresolved")
    a,b,c = r["coefficients_J_m"]
    phase = 4*pi*x_nm/packet["period_nm"]
    if not abs(phase)<1e8:
        raise ValueError("unresolved receiver phase")
    z = b*cos(phase)+c*sin(phase)
    status = "cancellation_limited" if a-abs(z)<=1e-12*packet["pair_J_m"] else "resolved"
    return dict(status=status,even_J_m=max(0.,a+z),odd_J_m=max(0.,a-z))


def positions(packet, limits_J_m, *, tolerance_nm=0.):
    """All common settings meeting upper limits after bounded placement error."""
    from math import acos
    if not isfinite(tolerance_nm) or tolerance_nm<0 or not limits_J_m:
        raise ValueError("require nonnegative placement tolerance and gate limits")
    period = packet["period_nm"]/2
    allowed = [(0.,period)]
    for index,limit in limits_J_m.items():
        if (type(index)!=int or not 0<=index<len(packet["gates"]) or
                not isfinite(limit) or limit<0):
            raise ValueError("expected gate index and nonnegative upper energy")
        row = packet["gates"][index]
        if row["status"]=="unresolved":
            return dict(status="unresolved")
        a,b,c = row["coefficients_J_m"]
        radius = hypot(b,c)
        if limit>=a+radius:
            continue
        if limit<a-radius or tolerance_nm>=period/2:
            return dict(status="infeasible",intervals_nm=[])
        if row["status"]=="flat_or_unresolved":
            return dict(status="unresolved")
        # The acceptable arc is symmetric about the minimum. Erode
        # before cutting at the coordinate seam, or a wrapping interval
        # would incorrectly lose its tolerance on both sides of zero.
        width = period*acos(max(-1.,min(1.,(a-limit)/radius)))/(2*pi)-tolerance_nm
        center = row["minimum_x_nm"]
        allowed = [(max(u,x-width),min(v,x+width)) for u,v in allowed
                   for x in (center-period,center,center+period)
                   if max(u,x-width)<=min(v,x+width)]
        if not allowed:
            return dict(status="infeasible",intervals_nm=[])
    return dict(status="compatible",intervals_nm=allowed,repeat_nm=period,
                tolerance_nm=tolerance_nm,limits_J_m=limits_J_m)


def clock_positions(plus, minus, *, limits_J_m, tolerance_nm, offset_fs, panels,
                    gates_fs, spectral_error=None, **kwargs):
    """Bracket acceptable settings over a continuous common shutter offset."""
    lo,hi = offset_fs
    if not (isfinite(hi-lo) and lo<hi and type(panels)==int and 1<=panels<=128
            and 1<=len(gates_fs)==len(limits_J_m) and len(gates_fs)*(panels+1)<=256):
        raise ValueError("expected finite clock interval, panels and one limit per gate")
    nodes = [lo+(hi-lo)*j/panels for j in range(panels)]+[hi]
    if any(x>=y for x,y in zip(nodes,nodes[1:])):
        raise ValueError("clock grid below floating point resolution")
    windows = [[a+t,b+t] for a,b in gates_fs for t in nodes]
    packet = gates(plus,minus,gates_fs=windows,**kwargs)
    limits = {j:limits_J_m[j//len(nodes)] for j in range(len(windows))}
    outer = positions(packet,limits,tolerance_nm=tolerance_nm)
    # Bound the derivative of intensity using frequency differences.
    # Each gate's second derivative is a difference at its two ends.
    dw = packet["domega_rad_fs"]
    bandwidth = (len(plus)-1)*dw
    cap = sum(abs(p)+abs(m) for p,m in zip(plus,minus))/2**.5
    h = max(y-x for x,y in zip(nodes,nodes[1:]))
    margin = 2*bandwidth*cap**2*(dw/(2*pi))*h**2/8
    if not isfinite(margin):
        raise ValueError("unresolved shutter interpolation")
    radii = [0.]*len(gates_fs)
    if spectral_error is not None:
        from math import sqrt
        p,m = spectral_error["plus"],spectral_error["minus"]
        if not (isinstance(spectral_error["source"],str) and spectral_error["source"].strip()
                and len(p)==len(m)==len(plus) and all(isfinite(x) and x>=0 for x in (*p,*m))):
            raise ValueError("expected sourced absolute complex radii in sqrt(J/m)")
        errors = [(x+y)/sqrt(2) for x,y in zip(p,m)]
        if not isfinite(sum(errors)):
            raise ValueError("unresolved spectral errors")
        # The gated error norm cannot exceed either its whole-period
        # norm or the time-domain peak times sqrt(window duration).
        radii = [min(hypot(*errors),sum(errors)*sqrt((b-a)*dw/(2*pi)))
                 for a,b in gates_fs]
        target = {j:sqrt(v)-radii[j//len(nodes)] for j,v in limits.items()}
        tightened = {j:v*v-margin for j,v in target.items()} if min(target.values())>=0 else {}
    else:
        tightened = {j:v-margin for j,v in limits.items()}
    inner = (positions(packet,tightened,tolerance_nm=tolerance_nm)
             if tightened and min(tightened.values())>=0 else dict(status="unresolved"))
    status = ("infeasible" if outer["status"]=="infeasible" else
              "compatible" if inner["status"]=="compatible" else "unresolved")
    return dict(status=status,inner=inner,outer=outer,interpolation_J_m=margin,
                spectral_error=spectral_error,gate_error_sqrt_J_m=radii,
                offset_fs=offset_fs,panels=panels,source=packet["source"],gates_fs=gates_fs,
                tolerance_nm=tolerance_nm,limits_J_m=limits_J_m)
