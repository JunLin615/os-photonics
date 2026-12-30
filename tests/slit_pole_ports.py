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
