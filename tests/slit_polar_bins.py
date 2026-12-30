"""Invisible odd response in a single pixel with nonzero coherent slope coupling."""
from math import radians,sin,cos
from os_photonics.slit_polar import infer,nodes
from os_photonics.slit_response_matrix import calibrate


def disk(x):
    return dict(center=[x.real,x.imag],radius=0)


def scan(slope):
    h = radians(5.)
    a,b = .3+.5j,.1-.04j
    rows = []
    for t in nodes(3):
        u = radians(t)
        # Integral of (1+i*slope*x) cos(u+h*x) dx/2.
        y = cos(u)*sin(h)/h-1j*slope*sin(u)*(sin(h)/h-cos(h))/h
        rows.append(dict(angle_deg=t,S1=disk(a+b*y),S2=disk(b+a*y)))
    return dict(source="analytic",wavelength_nm=532,irradiance_W_m2=1000,half_deg=5.,
                counter=[0,1],margin_N=1e-30,amplitude_tail=0,readings=rows)


truth = infer(**scan(0))["center_N"]
base = dict(edges=[-1,1],weights=[[[1,0]]]*4,bin_errors=[0])
for slope in (-.5,.5):
    result = infer(**scan(slope),response=dict(base,energy_upper=1+slope**2/3))
    lo,hi = result["conditional_N"]
    assert lo<=truth<=hi
    assert result["response"]["mode_errors"][0]==0
    lo,hi = infer(**scan(slope),response=dict(base,flat_bins=True))["conditional_N"]
    assert not lo<=truth<=hi

frame = dict(counts=[[2*10**12,0],[10**12]*2,[0,2*10**12],[10**12]*2],
             events_per_unit=10**12,reference=1,saturated=False)
power = dict(count=10**12,dark=0,duration_ratio=10,scale=[10**12]*2,
             matched=True,unsaturated=True,poisson=True,stable_dark=True)
case = dict(source="analytic",angles=nodes(3),edges=[-1,1],pilots=[frame],power=power,
            alpha=.05,ideal_steps=True,stationary=True,independent_poisson=True,matched=True)
assert calibrate(**case)["status"]=="bounded"
assert calibrate(**dict(case,power=dict(power,count=10**10)))["status"]=="incompatible"
assert calibrate(**dict(case,matched=False))["status"]=="unresolved"
