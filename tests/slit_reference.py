"""Check endpoint handling, unavailable common phase and tight budget exhaustion."""
from os_photonics.slit_reference import calibrate, _half
from os_photonics.utilities import guide
q = guide("slit_reference")["example"]
result = calibrate(**q)
assert result["status"]=="bounded"
for key,value in (("slope",.1),("phase_rad",.02)):
    lo,hi = result[key]
    assert lo<value<hi and hi-lo<.00004
assert calibrate(**dict(q,phase_rad=[-.1,0]))["status"]=="incompatible"
assert calibrate(**dict(q,budget=1))["status"]=="unresolved"
assert calibrate(**dict(q,shared_reference=False))["status"]=="unresolved"
end = calibrate(**dict(q,slope=[.1,.1],phase_rad=[.02,.02]))
assert end["status"]=="bounded" and end["slope"]==[.1,.1]
# Independent phase choices erase the distinction between conjugate ramps.
for sign in (-1,1):
    a,b = _half(sign,.02)
    c,d = _half(sign,-.02)
    x,y = a+.1*b,c+.1*d
    gain = x/y
    assert abs(abs(gain)-1)<1e-14 and abs(y*gain-x)<1e-14

from os_photonics.slit_kernel import harmonic
from os_photonics.slit_family import bound
from os_photonics.slit_reference import solve
from math import cos
from cmath import exp

for h in (.018,1.1,3.):
    m = 128
    exact = harmonic(h,.37,0,first=2,phase=.018)[0]
    sample = 0j
    for i in range(m+1):
        x = 2*i/m-1
        weight = 1 if i in (0,m) else 4 if i%2 else 2
        sample += weight*x*x*exp(.018j*x)*cos(.37+h*x)/(3*m)
    assert abs(exact-sample)<1e-7
study = guide("slit_direction")["example"]["study"]
prior = bound(**dict(study,slit_slope=.1,slit_phase_rad=.02))
expanded = bound(**dict(study,slit_slope=.1,slit_phase_rad=.02,slope_error=.01,phase_error_rad=.001))
assert expanded["cost"]["phase"]>0 and expanded["lower"]<=prior["lower"]
case = dict(pilot=q,receiver=guide("slit_counts")["example"],alpha=.05,matched=True,center_calibrated=False)
assert solve(**case)["status"]=="unresolved"
try:
    solve(**dict(case,alpha=.01))
except ValueError:
    pass
else:
    raise AssertionError("risk exceeded")
