"""Exact dipole moments and omitted high angular harmonics."""
from math import pi,cos,sin,radians
from cmath import exp
from os_photonics.slit_polar import infer,nodes

z = -.2+.63j
scale = pi*(532/(2*pi))**2*1e-15/299792458
a,b = .5+.4j,.27-.05j
# S1=a+b*mu, S2=b+a*mu. Both channels have the same linear intensity term.
exact = scale*(4*((a+b)-z.conjugate()*(a-b)).real-8*(a*b.conjugate()).real/3)
for order in (1,3,12):
    for half in (0,1.5):
        h = radians(half)
        rows = []
        for t in nodes(order):
            v = cos(radians(t))*(sin(h)/h if h else 1)
            def disk(w):
                return dict(center=[w.real,w.imag],radius=0)
            rows.append(dict(angle_deg=t,S1=disk(a+b*v),S2=disk(b+a*v)))
        args = dict(source="dipole",wavelength_nm=532,irradiance_W_m2=1000,
                    counter=[z.real,z.imag],readings=rows,half_deg=half,
                    amplitude_tail=0,margin_N=1e-30)
        out = infer(**args)
        assert abs(out["center_N"]-exact)<1e-31

# Omitted cosine and independent adversarial errors on point samples.
for phase in range(6):
    tail = 1e-4*exp(1j*phase)
    def field(theta):
        v = cos(theta)
        return a+b*v+tail*cos(5*theta),b+a*v+tail*cos(6*theta)
    rows = []
    for j,t in enumerate(nodes(3)):
        u,v = field(radians(t))
        def observe(y):
            p = y+1e-5*exp(1j*j)
            return dict(center=[p.real,p.imag],radius=1e-5)
        rows.append(dict(angle_deg=t,S1=observe(u),S2=observe(v)))
    n = 512
    recoil = 0.
    for i in range(n+1):
        theta = pi*i/n
        f = sum(abs(y)**2 for y in field(theta))
        recoil += (1 if i in (0,n) else 2 if i%2==0 else 4)*sin(theta)*cos(theta)*f
    force = scale*(4*(field(0)[0]-z.conjugate()*field(pi)[0]).real-recoil*pi/(3*n))
    request = dict(args,readings=rows,half_deg=0,amplitude_tail=abs(tail))
    lo,hi = infer(**request)["conditional_N"]
    assert lo<=force<=hi
for bad in (dict(half_deg=23),dict(readings=rows[::-1]),dict(amplitude_tail=-1)):
    try:
        infer(**dict(request,**bad))
    except ValueError:
        continue
    raise AssertionError(bad)
