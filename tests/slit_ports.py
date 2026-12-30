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

# Inject all five calibration errors at once, near their declared limits.
e = .0008
uncertainty = dict(transfer=e,gain=e,reference=e,step_rad=e,dark=3)
counts = []
for j,t in enumerate(angles):
    ref = 2*(1+e)*exp(1j*(radians(t)+(-1)**j*e))
    counts.append([round(g*(1-s*e)*1e12*abs(transfer*(1+1j*e)*field+s*ref)**2/2+d+s*3)
                   for g,s,d in zip(gains,(1,-1),dark)])
case.update(uncertainty=uncertainty,frame=dict(frame,counts=counts))
u,a = disk(**case)
v,b = disk(**case,all_steps=True)
assert abs(field-u)<=a and abs(field-v)<=b<=a
try:
    disk(**dict(case,uncertainty=dict(uncertainty,transfer=1)))
except ValueError:
    pass
else:
    raise AssertionError("accepted possibly vanishing gain")

# A calibrated nonorthogonal phase sequence must reproduce any signed
# complex projection and annihilate the constant bright-port offset.
from os_photonics.slit_difference import _weights,support
steps = [exp(-1j*radians(t)) for t in angles]
for u in (1j,1,-.1+.37j):
    coefficients = _weights(u,steps)
    assert abs(sum(coefficients))<1e-14
    assert abs(sum(v*b for v,b in zip(steps,coefficients))-u)<1e-14
    ports = dict(case)
    del ports["alpha"]
    charge = support([dict(ports=ports)],[v],[b],[u],case["alpha"])
    assert (u*(v-field)).real<=charge
