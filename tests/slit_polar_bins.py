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

# Common unresolved slopes, including an arbitrary complex direction.
for j in range(23):
    from cmath import exp
    slope = .4*exp(.37j*j)
    response = dict(base,energy_upper=1+abs(slope)**2/3)
    out = infer(**scan(slope),response=response,common_detector=True)
    lo,hi = out["conditional_N"]
    assert lo<=truth<=hi
    assert "detector" in out["cost_N"]

detector = dict(case)
del detector["alpha"],detector["angles"]
from os_photonics.slit_polar_counts import solve
receiver = []
for row in scan(0)["readings"]:
    item = dict(angle_deg=row["angle_deg"])
    for ch in ("S1","S2"):
        v = complex(*row[ch]["center"])
        counts = [[round(1e12*abs(v+s*r)**2/2) for s in (1,-1)] for r in (1,1j,-1,-1j)]
        item[ch] = dict(frame,counts=counts)
    receiver.append(item)
imag = dict(frame,counts=frame["counts"][-1:]+frame["counts"][:-1])
q = dict(scan(0),readings=receiver,detector=detector,alpha=.05,stationary=True,
         independent_poisson=True,axes=dict(real=frame,imag=imag,stable=True),
         monitor=dict(forward=frame,reverse=imag,source="synthetic",matched=True,
                      ideal_steps=True,transfer=0,stationary=True,independent_poisson=True))
del q["counter"]
out = solve(**q)
assert out["status"]=="bounded" and out["allocations"]==28
a,b = out["shared"]["conditional_N"]
c,d = out["separate_detector"]["conditional_N"]
assert c<=a<=truth<=b<=d

# Shifted dipole means with a shared center shift and independent deviations.
from cmath import exp
for j in range(10):
    shared = .06*cos(j)
    scan_data = scan(0)
    gain = 1+.01*exp(.7j*j)
    for i,row in enumerate(scan_data["readings"]):
        for k,key in enumerate(("S1","S2")):
            t = radians(row["angle_deg"]+shared+.02*sin(i+.4*k))
            x = cos(t)*sin(radians(5))/radians(5)
            a,b = .3+.5j,.1-.04j
            row[key] = disk((a+b*x if k==0 else b+a*x)/gain)
    out = infer(**scan_data,response=dict(base,energy_upper=1),common_detector=True,
                pointing_deg=.06,differential_deg=.02,gain_radius=.01)
    lo,hi = out["conditional_N"]
    assert lo<=truth<=hi
for bad in (-.01,18):
    try:
        infer(**scan(0),pointing_deg=bad)
    except ValueError:
        continue
    raise AssertionError("invalid angle uncertainty")

for order in (1,2):
    out = solve(**q,order=order)
    lo,hi = out["shared"]["conditional_N"]
    assert lo<=truth<=hi
assert solve(**q,order=4)["status"]=="unresolved"

# Independent receiver calibration at each angle and polarization.
from os_photonics.slit_response_matrix import calibrate_pixels
data = scan(0)
pilots = []
for i,row in enumerate(data["readings"]):
    phase = (i+1)*.3
    sample = dict(angle_deg=row["angle_deg"])
    for k,ch in enumerate(("S1","S2")):
        v = (.8+.2*k)*exp(1j*phase*(1-2*k))
        row[ch] = disk(complex(*row[ch]["center"])*v)
        counts = [[round(1e12*abs(v+s*r)**2/2) for s in (1,-1)] for r in (1,1j,-1,-1j)]
        sample[ch] = [dict(frame,counts=counts)]
    pilots.append(sample)
settings = dict(source="analytic",edges=[-1,1],pilots=pilots,alpha=.05,ideal_steps=True,
                stationary=True,independent_poisson=True,matched=True,flat_bins=True)
response = calibrate_pixels(**settings)["response"]
result = infer(**data,response=response)
assert abs(result["center_N"]-truth)<1e-30
assert result["conditional_N"][0]<=truth<=result["conditional_N"][1]
assert set(result["response"])=={"S1","S2"}
assert calibrate_pixels(**dict(settings,flat_bins=False))["status"]=="unresolved"
for bad in (dict(response=dict(response,angles=nodes(4))),
            dict(response=response,common_detector=True)):
    try:
        infer(**data,**bad)
    except ValueError:
        continue
    raise AssertionError("invalid pixel calibration")
