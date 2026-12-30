"""Known calibration recovery and transfer-normalized phase geometry."""
from cmath import exp
from math import radians
from os_photonics.slit_ports import disk

field = .57+.23j
transfer = -.37+.81j
angles = [23,108,201,295]
gains = [.8,1.35]
dark = [31,77]
counts = []
for t in angles:
    reference = 2*exp(1j*radians(t))
    counts.append([round(g*1e12*abs(transfer*field+s*reference)**2/2+d)
                   for g,s,d in zip(gains,(1,-1),dark)])
frame = dict(reference=2,counts=counts,events_per_unit=10**12,saturated=False)
case = dict(frame=frame,gains=gains,steps_deg=angles,dark=dark,alpha=.01,
            transfer=[transfer.real,transfer.imag])
v,r = disk(**case)
assert abs(v-field)<r<1e-5
assert disk(**dict(case,steps_deg=[0,180,0,180])) is None
assert disk(**dict(case,transfer=[0,0])) is None
try:
    disk(**dict(case,frame=dict(frame,saturated=True)))
except ValueError:
    pass
else:
    raise AssertionError("saturation not rejected")
