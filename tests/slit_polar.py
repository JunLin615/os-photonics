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

# Directly replay gain and incidence disks, allowing different phase errors
# in both detector components, including simultaneous changes.
from copy import deepcopy
case = dict(request,amplitude_tail=0,counter_radius=.02,gain_radius=.05)
bounds = infer(**case)
lo,hi = bounds["conditional_N"]
assert bounds["gain_shift_N"][0]<0<bounds["gain_shift_N"][1]
for j in range(36):
    changed = deepcopy(case)
    gain = 1+changed.pop("gain_radius")*exp(1j*j)
    ratio = z+changed.pop("counter_radius")*exp(.7j*j)
    changed["counter"] = [ratio.real,ratio.imag]
    for i,row in enumerate(changed["readings"]):
        for k,key in enumerate(("S1","S2")):
            d = row[key]
            v = gain*(complex(*d["center"])+d["radius"]*exp(1j*(j*.12+i+k)))
            d.update(center=[v.real,v.imag],radius=0)
    assert lo<=infer(**changed)["center_N"]<=hi

# Analytic inversion of a dipole scan for a different coherent pair.
from os_photonics.slit_polar import retune

def dipole(z):
    a,b = .44+.28j,.16-.03j
    rows = []
    for t in nodes(3):
        mu = cos(radians(t))
        rows.append(dict(angle_deg=t,S1=disk(a*(1+z)+b*mu*(1-z)),
                         S2=disk(b*(1-z)+a*mu*(1+z))))
    return dict(args,readings=rows,counter=[z.real,z.imag],half_deg=0)


for target in (1,-1,0,1j,-1j,.8-.2j):
    direct = infer(**dipole(target))
    command = [target.real,target.imag]
    out = retune(target=command,**dipole(.1+.8j))
    assert abs(out["center_N"]-direct["center_N"])<1e-31
    for j in range(12):
        data = dipole(.1+.8j+.02*exp(1j*j))
        data.update(counter=[.1,.8],counter_radius=.02)
        lo,hi = retune(target=command,**data)["conditional_N"]
        assert lo<=direct["center_N"]<=hi
for z in (-1,1,.96):
    assert retune(target=[0,1],counter_radius=.05,**dipole(z))["status"]=="unresolved"

# Resolve angular response from coherent bin weights. A symmetric flat
# response over nonuniform bins must give the same center as the DCT.
n = len(rows)
response = dict(edges=[-1,-.75,.125,1],weights=[[[.125,0],[.4375,0],[.4375,0]]]*n,radius=0)
for half in (0,.5,5.):
    scan = dict(request,half_deg=half)
    flat = infer(**scan)
    resolved = infer(**scan,response=response)
    assert abs(flat["center_N"]-resolved["center_N"])<1e-31
    assert resolved["response"]["inverse_defect"]<1e-12
for bad in [dict(response,weights=[[[0,0]]*3]*n),dict(response,radius=1)]:
    assert infer(**request,response=bad)["status"]=="unresolved"

# Integrate a dipole through two unequal complex sub-slits analytically.
for j in range(8):
    scan = dipole(.2+.9j)
    bins = []
    for i,row in enumerate(scan["readings"]):
        t = radians(row["angle_deg"])
        h = radians(3.)
        weights = [.3+.05j,.68-.04j]
        bins.append([[w.real,w.imag] for w in weights])
        u,v = [w+4e-6*exp(1j*(j+i+k)) for k,w in enumerate(weights)]
        x = (u*(sin(t)-sin(t-h))+v*(sin(t+h)-sin(t)))/h
        a,b = (.44+.28j)*(1.2+.9j),(.16-.03j)*(.8-.9j)
        row.update(S1=disk(a*(u+v)+b*x),S2=disk(b*(u+v)+a*x))
    resp = dict(edges=[-1,0,1],weights=bins,radius=8e-6)
    out = retune(target=[0,-1],**dict(scan,half_deg=3,response=resp))
    lo,hi = out["conditional_N"]
    assert lo<=infer(**dipole(-1j))["center_N"]<=hi

# Dense independent phase/radius sweep, interior stationary gain and tangency.
from os_photonics.slit_polar import _gain_range
for C in (1+.4j,-.2+.1j,0j,.6+0j):
    for R in (-.3,0.,.3):
        for power in ([.95,1.11],[.81,.95],[1.1,1.2],[1,1]):
            lo,hi = _gain_range(C,R,.15,power)
            for i in range(21):
                r = (power[0]+(power[1]-power[0])*i/20)**.5
                for j in range(-16,17):
                    q = r*exp(1j*j/100)
                    if abs(q-1)<=.15:
                        value = (q*C-C).real-R*(abs(q)**2-1)
                        assert lo-1e-14<=value<=hi+1e-14
assert _gain_range(1,.5,.2,[.9,1.1])[1]==0
assert _gain_range(0,0,.1,[1.21,1.5])==[0,0]
assert _gain_range(1,.5,.2,[2,3]) is None

# Joint annular sector: include ray endpoints and interior ray extrema.
for C in (1+.4j,-.2+.1j,0j,.6+0j):
    for R in (-.3,0.,.3):
        for window in ([.07,.05],[-.04,.06],[.08,0],[pi,pi]):
            lo,hi = _gain_range(C,R,.15,[.95,1.11],window)
            for i in range(21):
                r = (.95+.16*i/20)**.5
                for j in range(-16,17):
                    q = r*exp(1j*(window[0]+window[1]*j/16))
                    if abs(q-1)<=.15:
                        value = (q*C-C).real-R*(abs(q)**2-1)
                        assert lo-1e-14<=value<=hi+1e-14
assert _gain_range(1,.5,.1,None,[pi,.1]) is None
assert _gain_range(1,.5,.1,[1,1],[0,0])==[0,0]

# Irregular, obstructed and redundant centers with complex gains.
z = .15+.87j
angles = [17.,24.,37.,56.,73.,109.,130.,148.,159.]
irregular = []
weights = []
for i,t in enumerate(angles):
    w = (1+.1*cos(t))*exp(.11j*i)
    mu = cos(radians(t))
    a,b = (.44+.28j)*(1+z),(.16-.03j)*(1-z)
    irregular.append(dict(angle_deg=t,S1=disk(w*(a+b*mu)),S2=disk(w*(b+a*mu))))
    weights.append([[w.real,w.imag]])
case = dict(dipole(z),readings=irregular,response=dict(edges=[-1,1],weights=weights,radius=0))
for order in (1,2,5,8):
    out = retune(target=[0,1],order=order,**case)
    assert out["order"]==order and out["response"]["inverse_defect"]<1e-12
    assert abs(out["center_N"]-infer(**dipole(1j))["center_N"])<1e-30
assert infer(order=9,**case)["status"]=="unresolved"
for bad in (irregular[::-1],irregular+[irregular[-1]]):
    try:
        infer(**dict(case,readings=bad,order=2))
    except ValueError:
        continue
    raise AssertionError("invalid angular grid")

# The integrated kernel error alone does not cover a moving slit, even
# for a perfect flat detector. Evaluate shifted point samples analytically.
for mode in ("common","differential"):
    for direction in (-1,1):
        for explicit in (False,True):
            scan = dipole(z)
            a,b = (.44+.28j)*(1+z),(.16-.03j)*(1-z)
            truth = infer(**scan)["center_N"]
            for i,row in enumerate(scan["readings"]):
                delta = direction*.1*((-1)**i if mode=="differential" else 1)
                mu = cos(radians(row["angle_deg"]+delta))
                row.update(S1=disk(a+b*mu),S2=disk(b+a*mu))
            if explicit:
                scan["response"] = dict(edges=[-1,1],weights=[[[1,0]]]*4,radius=1e-8)
            scan["pointing_deg" if mode=="common" else "differential_deg"] = .1
            lo,hi = infer(**scan)["conditional_N"]
            assert lo<=truth<=hi, (mode,direction,explicit,lo,truth,hi)

from os_photonics.slit_polar import lobatto
for count in (2,9,17,65):
    grid = lobatto(count,11.,154.)
    assert grid[0]==11 and grid[-1]==154 and len(grid)==count
    assert all(x<y for x,y in zip(grid,grid[1:]))
    for i,t in enumerate(grid):
        x = (cos(radians(t))-cos(radians(154)))/(cos(radians(11))-cos(radians(154)))
        assert abs(2*x-1-cos(i*pi/(count-1)))<1e-14
for bad in [(1,0,180),(66,0,180),(4,0,181),(5,90,90),(3,0,1e-15)]:
    try:
        lobatto(*bad)
    except (ValueError,ArithmeticError):
        continue
    raise AssertionError(bad)
