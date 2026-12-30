"""Analytic dipole, finite slits, common complex scale and independent poles."""
from math import cos,pi,sin,radians
from cmath import exp
from os_photonics.slit_anchors import infer
from os_photonics.slit_polar import lobatto


def disk(v,e=0.):
    return dict(center=[v.real,v.imag],radius=e)


a,b = .47+.17j,.34-.1j
z = .31+.68j
scale = pi*(532/(2*pi))**2*1e-15/299792458
truth = scale*(4*((a+b)-z.conjugate()*(a-b)).real-8*(a*b.conjugate()).real/3)
h = radians(3.)
for order in (1,2,4,7,9):
    for trial in range(8):
        gain = 1+.001*exp(.38j*trial)
        rows = []
        for i,t in enumerate(lobatto(8,32,147)):
            mu = cos(radians(t))*sin(h)/h
            row = dict(angle_deg=t)
            for k,v in enumerate((a+b*mu,b+a*mu)):
                w = (1+1e-5*exp(.7j*(trial+i)))*v/gain+1e-6*exp(.39j*(k+i))
                row[("S1","S2")[k]] = disk(w,1e-6)
            rows.append(row)
        args = dict(source="analytic",wavelength_nm=532,irradiance_W_m2=1000,
                    counter=[z.real,z.imag],order=order,half_deg=3,readings=rows,
                    response=dict(edges=[-1,1],weights=[[[1,0]]]*8,radius=1e-5),
                    amplitude_tail=0,margin_N=1e-30,gain_radius=.001,residual_margin=1e-12,
                    forward=disk(a+b+1e-6j,1e-6),backward=disk(a-b-1e-6,1e-6))
        lo,hi = infer(**args)["conditional_N"]
        assert lo<=truth<=hi
assert infer(**dict(args,order=10))["status"]=="unresolved"
assert infer(**dict(args,order=2,forward=disk(a+b+.1)))["status"]=="incompatible"
assert infer(**dict(args,response=dict(args["response"],radius=.99)))["status"]=="unresolved"

# Nonflat detector within a slit. A linear gradient e*x contributes
# e*i times the first angular moment, with L1 norm |e|/2.
for phase in range(11):
    rows = []
    for i,t in enumerate(lobatto(9,40,140)):
        u = radians(t)
        slope = .0003*exp(.39j*(phase+i))
        mu = cos(u)*sin(h)/h+slope*sin(u)*(cos(h)-sin(h)/h)/h
        rows.append(dict(angle_deg=t,S1=disk(a+b*mu),S2=disk(b+a*mu)))
    case = dict(args,order=7,readings=rows,gain_radius=0,forward=disk(a+b),
                backward=disk(a-b),response=dict(edges=[-1,1],weights=[[[1,0]]]*9,radius=.00015))
    width = float("inf")
    for method in ("uniform","modal","local"):
        out = infer(**case,refinement=method)
        lo,hi = out["conditional_N"]
        assert lo<=truth<=hi and hi-lo<=width+1e-32
        width = hi-lo
