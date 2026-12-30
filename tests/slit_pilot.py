"""Half-slit inversion, validity declarations and transfer checks."""
from os_photonics.slit_pilot import _invert, calibrate, solve
from os_photonics.utilities import guide
from math import sqrt

for beta in (-1,-.2,0,.5,1):
    x = sqrt((1+beta+beta*beta/3)/(1-beta+beta*beta/3))
    assert abs(_invert(x)-beta)<1e-14
q = guide("slit_monitor")["example"]
monitor = dict(q["monitor"],independent_log=True)
args = dict(pilot=monitor,uniform_pilot=True,linear_amplitude=True,flat_phase=True)
lo,hi = calibrate(**args)["slope"]
assert lo<=0<=hi
for key in ("flat_phase","linear_amplitude","uniform_pilot"):
    assert calibrate(**dict(args,**{key:False}))["status"]=="unresolved"
assert calibrate(**dict(args,pilot=dict(monitor,direct=[10**7,10**10],
    swapped=[10**10,10**7])))["status"]=="incompatible"
trial = dict(args,alpha=.05,receiver=q["receiver"])
assert solve(**trial,matched=True)["receiver"]["sign"]=="negative"
assert solve(**trial,matched=False)["status"]=="unresolved"
