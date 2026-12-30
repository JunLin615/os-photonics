"""Balanced coherent blank, sphere dipole and vanishing pilot contrast."""
from math import pi,cos,radians
from os_photonics.slit_pole_ports import solve
from os_photonics.slit_polar import nodes


def frame(v):
    N = 10**12
    counts = [[round(N*abs(v+s*r)**2/2+d) for s,d in ((1,40),(-1,70))]
              for r in (1,1j,-1,-1j)]
    return dict(reference=1,events_per_unit=N,counts=counts,saturated=False)


a,b = .5+.23j,.12-.2j
rows = []
pilots = []
for t in nodes(3):
    u = cos(radians(t))
    rows.append(dict(angle_deg=t,S1=frame(a+b*u),S2=frame(b+a*u)))
    pilots.append(dict(angle_deg=t,S1=[frame(1)],S2=[frame(1)]))


def port(v,h):
    blank = .2+.4j
    return dict(input=[0,1],pilot=frame(blank+h*1j),signal=frame(blank+h*v),blank=frame(blank))


case = dict(source="analytic",wavelength_nm=532,irradiance_W_m2=1000,
            counter=[0,1],order=3,half_deg=0,readings=rows,amplitude_tail=0,
            margin_N=1e-30,residual_margin=1e-12,pilots=pilots,edges=[-1,1],
            alpha=.01,matched=True,flat_bins=True,ideal_steps=True,stationary=True,
            independent_poisson=True,forward=port(a+b,.7+.1j),backward=port(a-b,.4+.7j))
scale = pi*(532/(2*pi))**2*1e-15/299792458
truth = scale*(4*((a+b)+1j*(a-b)).real-8*(a*b.conjugate()).real/3)
out = solve(**case)
assert out["allocations"]==44
lo,hi = out["force"]["conditional_N"]
assert lo<=truth<=hi and abs(out["force"]["center_N"]-truth)<1e-30
other = solve(**case,shared_blank=False)
assert all(out[key]["radius"]<other[key]["radius"] for key in ("forward","backward"))
assert solve(**dict(case,forward=port(a+b,0)))["status"]=="unresolved"
assert solve(**dict(case,matched=False))["status"]=="unresolved"

# Uniform solid-angle averages of a linear field use the midpoint in mu.
for first,last in ((0.,.2),(2.,8.),(8.,32.)):
    x = (cos(radians(first))+cos(radians(last)))/2
    finite = dict(case,forward=port(a+b*x,.7+.1j),backward=port(a-b*x,.4+.7j),
                  annuli_deg=[[first,last]]*2)
    out = solve(**finite)["force"]
    assert abs(out["center_N"]-truth)<1e-30
    for key,v in (("forward",a+b),("backward",a-b)):
        disk = out["point_disks"][key]
        assert abs(complex(*disk["center"])-v)<=disk["radius"]
for limits in ((-1.,1.),(1.,1.),(0.,91.)):
    try:
        solve(**dict(case,annuli_deg=[limits]*2))
    except ValueError:
        continue
    raise AssertionError("invalid annulus")

# A linear response perturbation in normalized cosine u changes the
# dipole mean by the first moment times half the cosine span.
for slope in (.3,.25j,-.24+.1j):
    x = cos(radians(25.))
    y = (1+x)/2+(1-x)*slope/6
    finite = dict(case,forward=port(a+b*y,.7+.1j),backward=port(a-b*y,.4+.7j),
                  annuli_deg=[[0,25]]*2,annular_l1=[.16,.16],order=1)
    ramps = dict(forward=frame(.2+.4j+(.7+.1j)*slope/3),
                 backward=frame(.2+.4j+(.4+.7j)*slope/3))
    bounded = solve(**finite)["force"]
    result = solve(**finite,ramps=ramps)
    assert result["allocations"]==48
    out = result["force"]
    assert abs(out["center_N"]-truth)<1e-30
    assert out["conditional_N"][0]<=truth<=out["conditional_N"][1]
    assert out["conditional_N"][0]>bounded["conditional_N"][0]
    assert solve(**dict(finite,annular_l1=[0,0]),ramps=ramps)["status"]=="incompatible"

# Integrated strength in the same units as the blank-subtracted pilot.
def power(h,energy):
    return dict(count=round(1e12*abs(h)**2*energy+80),dark=800,duration_ratio=10,
                scale=[10**12]*2,matched=True,unsaturated=True,poisson=True,stable_dark=True)


def strengths(energy):
    return dict(forward=power(.7+.1j,energy),backward=power(.4+.7j,energy))


del finite["annular_l1"]
energy = 1+abs(slope)**2/3
out = solve(**finite,ramps=ramps,annular_power=strengths(energy))
assert out["status"]=="bounded" and out["allocations"]==52
for item in out["annular_energy"].values():
    assert item["energy"][0]<=energy<=item["energy"][1]
    assert item["l1"]>=abs(slope)/2
assert solve(**finite,ramps=ramps,annular_power=strengths(1.01))["status"]=="incompatible"
assert solve(**finite,annular_power=strengths(1.01))["status"]=="bounded"
assert solve(**finite,annular_power=strengths(.9))["status"]=="incompatible"

# Independent Gauss rule for exact polynomial response through order 7.
from os_photonics.slit_annuli import _basis
from math import acos
u = [.1488743389816312,.4333953941292472,.6794095682990244,
     .8650633666889845,.9739065285171717]
w = [.2955242247147529,.2692667193099963,.219086362515982,
     .1494513491505806,.0666713443086881]
disks = [dict(center=[.1,0],radius=0.),dict(center=[0,.04],radius=0.)]
for sign in (-1,1):
    row,errors = _basis(7,[15,64],sign,disks,1.1)
    left,right = cos(radians(15)),cos(radians(64))
    for m,v in enumerate(row):
        z = 0j
        for x,t in zip(u,w):
            for r in (x,-x):
                arg = sign*(left+right+(left-right)*r)/2
                H = 1+.3*r+.2j*(3*r*r-1)/2+.5j*(5*r**3-3*r)/2
                z += t*H*cos(m*acos(arg))/2
        assert abs(v-z)<=errors[m]+2e-14
        if m<=2:
            assert errors[m]==0
assert _basis(7,[15,64],1,disks,1.02) is None
pilot2 = {key:frame(.2+.4j) for key in ("forward","backward")}
out = solve(**finite,ramps=ramps,annular_power=strengths(energy),legendre=[pilot2])
assert out["status"]=="bounded" and out["allocations"]==56

# For fixed observed fields vary the incident extinction weight only.
prior = solve(**dict(case,counter_radius=.03))
lo,hi = prior["force"]["conditional_N"]
for t in range(0,360,15):
    from cmath import exp
    shift = .03*exp(1j*radians(t))
    assert lo<=truth-4*scale*(shift.conjugate()*(a-b)).real<=hi
monitored = dict(case)
del monitored["counter"]
drive = dict(source="analytic drive",forward=frame(.8),reverse=frame(.8j),
             transfer=1e-6,stationary=True,matched=True,ideal_steps=True,
             independent_poisson=True)
out = solve(**monitored,drive=drive)
assert out["status"]=="bounded" and out["allocations"]==48
assert abs(complex(*out["drive"]["center"])-1j)<=out["drive"]["radius"]
assert out["force"]["cost_N"]["beam"]>0
assert solve(**monitored,drive=dict(drive,forward=frame(0)))["status"]=="unresolved"
try:
    solve(**case,drive=drive)
except ValueError:
    pass
else:
    raise AssertionError("ambiguous drive input")

# The integrated energy is per visible pixel. A missing power meter
# cannot be replaced by a flat-bin assertion.
measured = [dict(row,S1_power=power(1,1),S2_power=power(1,1)) for row in pilots]
test = dict(case,flat_bins=False,pilots=measured)
out = solve(**test)
assert out["status"]=="bounded" and out["allocations"]==60
assert len(out["calibration"]["energy"]["S1"])==len(rows)
lo,hi = out["force"]["conditional_N"]
assert lo<=truth<=hi
assert solve(**dict(case,flat_bins=False))["status"]=="unresolved"
measured[1]["S2_power"] = power(1,.9)
assert solve(**test)["status"]=="incompatible"

# A full-slit linear response has Legendre moments 1, s/3, 0.
for count in (2,3):
    rows = []
    frames = []
    h = radians(3.)
    from math import sin
    for i,t in enumerate(nodes(3)):
        row,pilot = dict(angle_deg=t),dict(angle_deg=t)
        for j,key in enumerate(("S1","S2")):
            s = .2j*(-1)**(i+j)
            mu = cos(radians(t))*sin(h)/h+s*sin(radians(t))*(cos(h)-sin(h)/h)/h
            row[key] = frame(a+b*mu if j==0 else b+a*mu)
            pilot[key] = [frame(v) for v in (1,s/3,0)[:count]]
            pilot[key+"_power"] = power(1,1+abs(s)**2/3)
        rows.append(row)
        frames.append(pilot)
    q = dict(case,flat_bins=False,pilots=frames,edges=None,readings=rows,
             pixel_masks=[0.]*count,half_deg=3.)
    out = solve(**q)
    lo,hi = out["force"]["conditional_N"]
    assert lo<=truth<=hi
    assert abs(out["force"]["center_N"]-truth)<hi-lo
    wider = solve(**dict(q,pixel_masks=[.001]*count))["force"]["conditional_N"]
    assert wider[0]<=lo<=hi<=wider[1]

# Direct power in the difference port, including residual reference
# mismatch and a zero-signal frame with dark counts.
from os_photonics.slit_pole_ports import mask_bounds
settings = dict(source="analytic nulls",frames=[power(1,v*v) for v in (0,.001,.01)],
                transfer=[.00005]*3,common_masks=True)
result = mask_bounds(**settings,alpha=.01)
assert all(x>=v+.00005 for x,v in zip(result["pixel_masks"],(0,.001,.01)))
test = dict(q,mask_monitor=settings)
del test["pixel_masks"]
measured = solve(**test)
assert measured["allocations"]==98
assert measured["status"]=="bounded"
assert solve(**dict(test,mask_monitor=dict(settings,common_masks=False)))["status"]=="unresolved"
try:
    solve(**q,mask_monitor=settings)
except ValueError:
    pass
else:
    raise AssertionError("ambiguous mask calibration")

# Unknown annular edges, held fixed in normalized solid-angle coordinates.
from os_photonics.slit_annuli import _geometry,_mean
from fractions import Fraction


def endpoint_means(limits,sign):
    a,b = [sign*Fraction(cos(radians(t))) for t in limits]
    prev,current = [0],[1]
    for m in range(13):
        yield float(sum(c*(a**(i+1)-b**(i+1))/(i+1)
                        for i,c in enumerate(current))/(a-b))
        updated = [0,1] if m==0 else [0]+[2*c for c in current]
        for i,c in enumerate(prev):
            updated[i] -= c
        prev,current = current,updated


limits = [4.,10.]
edges = [.007,.01]
drift = _geometry(limits,edges,0.)
for sign in (-1,1):
    nominal = _mean(12,limits,sign)
    for i in (-1,1):
        for j in (-1,1):
            shifted = endpoint_means([4+i*edges[0],10+j*edges[1]],sign)
            assert all(abs(x-y)<=m*m*drift+1e-14 for m,(x,y) in enumerate(zip(nominal,shifted)))
for err in [[-1.,0.],[5.,0.],[0.,81.],[3.,3.]]:
    try:
        _geometry(limits,err,0.)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted invalid annulus interval")
