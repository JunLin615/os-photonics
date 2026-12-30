"""Incident monitor guards, ideal quadrature and arbitrary complex disk force."""
from cmath import exp
from os_photonics import solve
from os_photonics.slit_counter import calibrate
from os_photonics.slit_direction import interval
from os_photonics.utilities import guide

bright = dict(reference=2,events_per_unit=10**12,saturated=False,
              counts=[[4500000000000,500000000000],[2500000000000]*2,
                      [500000000000,4500000000000],[2500000000000]*2])
imag = dict(bright,counts=bright["counts"][-1:]+bright["counts"][:-1])
dark = dict(bright,counts=[[1,1]]*4)
q = dict(forward=bright,reverse=imag,transfer=1e-6,matched=True,ideal_steps=True,
         stationary=True,independent_poisson=True,source="synthetic",alpha=.01)
out = calibrate(**q)
assert out["center"]==[1.,0.] and out["radius"]>1e-6
for key in ("forward","reverse","matched","ideal_steps"):
    assert calibrate(**dict(q,**{key:dark if key in ("forward","reverse") else False}))["status"]=="unresolved"

case = guide("slit_direction")["example"]
z = -.38+.79j
trial = interval(**dict(case,counter=[z.real,z.imag],common_complex_error=.02))
for j in range(8):
    v = z*(1+.02*exp(.7853981633974483j*j))
    model = dict(task="mie",wavelength_nm=532,n=[1.5,.01],radius_nm=142.08,max_order=12,
                 counter=dict(amplitude=[v.real,v.imag]),force_irradiance_W_m2=1000)
    actual = solve(model)["result"]["standing"]["longitudinal_N"]
    assert abs(actual-trial["center_N"])<=trial["remainder"]["illumination_N"]
try:
    interval(**case,common_complex_error=.01,common_amplitude_error=.02)
except ValueError:
    pass
else:
    raise AssertionError("overlapping counter models")

# A monitored ±i ratio alone does not establish accurate ±1 phase cycling.
from os_photonics.slit_counter import solve as transfer
receiver = guide("slit_counts")["example"]
del receiver["common_phase_deg"]
receiver["study"]["readings"][0]["counter"] = [1,0]
request = dict(monitor=dict(q,matched=False),slit=dict(receiver=receiver,alpha=.01),alpha=.02)
try:
    transfer(**request)
except ValueError:
    pass
else:
    raise AssertionError("missing cycle declaration")
assert transfer(**request,phase_cycle=True)["status"]=="unresolved"

from os_photonics.slit_counter import cycle
assert cycle(monitors={},slit=request["slit"],alpha=.05)["status"]=="unresolved"
# Each reading uses its own command ratio even at the same nominal angle.
case = guide("slit_direction")["example"]
common = interval(**case,common_complex_error=1e-4)
shared = interval(**case,common_complex_error=1e-4,
                  beam_groups=dict(labels=["a"]*4,radii={"a":1e-4}))
split = interval(**case,common_complex_error=1e-4,
                 beam_groups=dict(labels=["a","a","b","b"],radii={"a":1e-4,"b":1e-4}))
assert shared==common
assert split["phase_cost"]>=common["phase_cost"]
