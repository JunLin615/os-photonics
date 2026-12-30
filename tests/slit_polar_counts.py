"""Check direct Poisson replay with reflected quadratures and dark offsets."""
from math import pi,cos,radians
from os_photonics.slit_polar import nodes
from os_photonics.slit_polar_counts import solve


def frame(v,ideal=False):
    refs = (2,2j,-2,-2j) if ideal else (2,-2j,-2,2j)
    raw = [[round(1e12*abs(v+s*r)**2/2+d) for s,d in ((1,45),(-1,80))] for r in refs]
    return dict(reference=2,events_per_unit=10**12,counts=raw,saturated=False)


a,b = .2+.3j,.4-.08j
rows = [dict(angle_deg=t,S1=frame(a+b*cos(radians(t))),S2=frame(b+a*cos(radians(t))))
        for t in nodes(4)]
case = dict(source="synthetic",wavelength_nm=532,irradiance_W_m2=1000,readings=rows,half_deg=0,
            axes=dict(real=frame(1),imag=frame(1j),stable=True),alpha=.05,stationary=True,
            independent_poisson=True,amplitude_tail=0,margin_N=1e-28,
            monitor=dict(forward=frame(1,True),reverse=frame(1j,True),matched=True,source="ideal",
                         ideal_steps=True,stationary=True,transfer=0,independent_poisson=True))
scale = pi*(532/(2*pi))**2*1e-15/299792458
exact = scale*(4*((a+b)+1j*(a-b)).real-8*(a*b.conjugate()).real/3)
out = solve(**case)
assert out["allocations"]==28 and out["status"]=="bounded"
a,b = out["independent"]["conditional_N"]
c,d = out["shared"]["conditional_N"]
assert a<=c<=exact<=d<=b and d-c<b-a
assert solve(**dict(case,stationary=False))["status"]=="unresolved"
assert solve(**dict(case,monitor=dict(case["monitor"],forward=frame(0))))["status"]=="unresolved"
assert solve(**dict(case,axes=dict(case["axes"],imag=frame(1))))["status"]=="unresolved"
response = dict(edges=[-1,1],weights=[[[1,0]]]*5,radius=1e-6)
out = solve(**case,response=response)
assert out["shared"]["conditional_N"][0]<=exact<=out["shared"]["conditional_N"][1]
assert solve(**case,response=dict(response,radius=1))["status"]=="unresolved"

def port(k):
    return dict(count=k,dark=0,duration_ratio=10,scale=[1e9,1e9],matched=True,
                unsaturated=True,poisson=True,stable_dark=True)
power = dict(reference=port(10**9),detector=port(10**9),same_field=True)
out = solve(**case,power=power)
assert out["allocations"]==32 and out["gain_power"][0]<1<out["gain_power"][1]
assert solve(**case,power=dict(power,detector=port(0)))["status"]=="unresolved"
assert solve(**case,power=dict(power,reference=port(2*10**9)))["status"]=="incompatible"
phase = dict(case["monitor"],reverse=frame(.92,True))
out = solve(**case,power=power,phase_monitor=phase)
assert out["allocations"]==36 and abs(out["gain_phase"][0])<out["gain_phase"][1]
assert solve(**case,phase_monitor=dict(phase,reverse=frame(0)))["status"]=="unresolved"
assert solve(**case,phase_monitor=dict(phase,reverse=frame(-1)))["status"]=="incompatible"
