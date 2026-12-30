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
