"""Check throughput guards and direct angular integration of a shifted response."""
import cmath
from math import radians
from os_photonics.slit_moments import solve, _correction
from os_photonics.slit_family import _field,_coefficients
from os_photonics.utilities import guide

receiver = guide("slit_counts")["example"]
del receiver["alpha"]
study = receiver["study"]
frame = dict(reference=2,events_per_unit=10**12,counts=[[1,1]]*4,saturated=False)
case = dict(receiver=receiver,pilot=[frame]*3,alpha=.05,matched=True,drift=.01,modulus_cap=1.2)
assert solve(**case)["reason"]=="pilot throughput may vanish"
assert solve(**dict(case,matched=False))["status"]=="unresolved"
try:
    solve(**dict(case,drift=1))
except ValueError:
    pass
else:
    raise AssertionError("accepted vanishing scale")

report = _coefficients(532,142.08,[1.5,.01],12,.02,study["index_radius"])
n = 64
x = [2*i/n-1 for i in range(n+1)]
w = [(1 if i in (0,n) else 4 if i%2 else 2)/(3*n) for i in range(n+1)]
a = [v*(1+.3*t)*cmath.exp(1j*(.27*t-.6*t*t+.21*t**3)) for t,v in zip(x,w)]
def moment(k):
    z = sum(v*t**k for v,t in zip(a,x))/sum(a)
    return dict(center=[z.real,z.imag],radius=0)

for row in study["readings"]:
    offset = -.087
    gain = 1+.0009j
    z = complex(*row["counter"])*(1-9e-6)*cmath.exp(1j*radians(.0007))
    component = int(row["channel"]=="S2")
    shift,error = _correction(study,row,report,moment(1),moment(2),1/abs(sum(a)),
                              1e-5+radians(.001))
    def angle(t):
        return _field(report,z,90+offset+.5*t,component,0,0,0)[0]
    direct = gain*sum((v/sum(a)-u)*angle(t) for t,v,u in zip(x,a,w))
    assert abs(direct-shift)<error<abs(direct)

# A zero reference in any one group must not silently select common mode.
bright = dict(frame,counts=[[4500000000000,500000000000],[2500000000000]*2,
                            [500000000000,4500000000000],[2500000000000]*2])
case.update(pilot=[bright,frame,frame])
center = dict(pilot=bright,stable=True,blocks={"5":bright,"16":frame})
assert solve(**case,center=center)["reason"]=="center reference may vanish"
assert solve(**case,center=dict(center,blocks={"5":bright}))["status"]=="unresolved"
assert solve(**case,center=dict(center,stable=False))["status"]=="unresolved"
center["blocks"]["16"] = bright
assert solve(**case,center=dict(center,pilot=frame))["reason"]=="center reference may vanish"
a = solve(**case,center=center)["projection"]
b = solve(**case)["projection"]
assert abs(complex(*a["center"])-complex(*b["center"]))<1e-14
assert a["radius"]>b["radius"]>0

# Equal columns cannot define two quadratures. A reflected basis can.
from os_photonics.slit_axes import calibrate
axes = dict(real=bright,imag=bright,stable=True)
assert solve(**case,axes=axes)["status"]=="unresolved"
assert solve(**case,axes=dict(axes,stable=False))["status"]=="unresolved"
axes["imag"] = dict(bright,counts=bright["counts"][1:]+bright["counts"][:1])
read,report = calibrate(axes,.001,"synthetic reflected Q")
assert abs(report["sigma_min"]-1)<1e-14
assert read(axes["imag"])[0]==1j and read(bright)[0]==1

# Compare shared-column products and quotients against direct perturbations
# with opposite independent residuals and the same two complex axes.
from os_photonics.slit_axes import _Transfer
x = _Transfer(.6+.3j,.05,.02j,.01)
y = _Transfer(.5-.2j,.04,-.01j,.02)
z = _Transfer(-.8j,-.05,.04j,.003)
q = (x*y+z)/y
for i in range(21):
    for j in range(23):
        a,b = cmath.exp(.3j*i),cmath.exp(.28j*j)
        def exact(t,d):
            return t.z+a*t.a+b*t.b+d*t.rem
        u,v,w = exact(x,a*b),exact(y,-a),exact(z,b)
        assert abs((u*v+w)/v-q.z)<=q.radius()
try:
    x/_Transfer(1,1)
except ZeroDivisionError:
    pass
else:
    raise AssertionError("unsafe denominator")
