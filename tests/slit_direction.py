"""Check the conditional sign and arbitrary complex counter amplitudes."""
from os_photonics import solve
from os_photonics.utilities import guide
from os_photonics.slit_direction import interval

q = guide("slit_direction")["example"]
r = interval(**q)
assert r["sign"]=="negative" and r["conditional_N"][1]<-1e-23
assert r["prior_N"][0]<0<r["prior_N"][1]
assert all(row["angle_deg"]==90 for row in q["study"]["readings"])
free = interval(**dict(q,study=dict(q["study"],offset_links=None)))
assert free["conditional_N"][0]<9.99e-24<free["conditional_N"][1]
for counter in ([0,0],[.2,-.7],[-1,.3],[0,-1]):
    trial = interval(**dict(q,counter=counter))
    model = dict(task="mie",wavelength_nm=532,n=[1.5,.01],radius_nm=142.08,max_order=12,
                 counter=dict(amplitude=counter),force_irradiance_W_m2=1000)
    exact = solve(model)["result"]["standing"]["longitudinal_N"]
    assert abs(trial["center_N"]-exact)<1e-30
    lo,hi = trial["conditional_N"]
    a,b = trial["prior_N"]
    assert a-1e-34<=lo<=hi<=b+1e-34

from math import cos,sin,radians
assert interval(**q,common_phase_deg=.01)["sign"]=="negative"
assert interval(**q,common_phase_deg=.1)["sign"]=="unresolved"
for phase in (-.1,15,90):
    t = radians(phase)
    out = solve(dict(model,counter=dict(amplitude=[-sin(t),cos(t)])))["result"]["standing"]
    assert abs(out["longitudinal_N"]-r["center_N"]*cos(t))<1e-30
try:
    interval(**dict(q,counter=[1,0]),common_phase_deg=.1)
except ValueError:
    pass
else:
    raise AssertionError("unexpected phase normalization")

assert interval(**q,common_amplitude_error=1e-5,common_phase_deg=.01)["sign"]=="negative"
assert interval(**q,common_amplitude_error=1e-4)["sign"]=="unresolved"
for limit in (.0001,.01):
    envelope = interval(**q,common_amplitude_error=limit,common_phase_deg=.01)
    for a in (-limit,limit):
        t = radians(.01)
        z = [-(1+a)*sin(t),(1+a)*cos(t)]
        actual = solve(dict(model,counter=dict(amplitude=z)))["result"]["standing"]["longitudinal_N"]
        lo,hi = envelope["prior_N"]
        assert lo<=actual<=hi
