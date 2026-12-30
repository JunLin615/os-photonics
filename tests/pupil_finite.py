"""Independent angular and power checks of a finite tail."""
from fractions import Fraction as F
from types import SimpleNamespace
from math import radians,sin,sqrt
from os_photonics.pupil_guard import _band_columns
from os_photonics.pupil_radiometry import _partition

# Asymmetric trapezoids and an empty interval.
nodes = list(map(F,[610,620,640,660,670]))
density = list(map(F,[0,0,2,1,0]))
pieces = _partition(nodes,density,4)
assert sum(w for a,b,w in pieces)==1 and len(pieces)==12
assert sum(w for a,b,w in pieces if b<=640)==F(20,55)
assert sum(w for a,b,w in pieces if a>=660)==F(5,55)

windows = {"red":[610,670],"blue":[400,400]}
columns = _band_columns({"bands":["core","blue","red"]},windows,2,(510,550),{"red":pieces})
optics = SimpleNamespace(_metadata=dict(limit=.2,angle_panels=4),_stack=dict(substrate_n=1.5),
                         _film=[(F(3),)])
blue,red = columns(optics,[(45,45)],(1,1))
h = sin(radians(45))**2
air,glass = sqrt(1-h),sqrt(1.5**2-h)
values = [3*(4*a*b/(a+b)**2-.2) for a,b in ((air,glass),(1/air,1.5**2/glass))]
for pair in (blue,red):
    (a,),(b,) = pair
    assert a<=min(values) and b>=max(values)
    assert abs(a-min(values))<1e-7 and abs(b-max(values))<1e-7
print("Integrated power and both Fresnel endpoints passed")
