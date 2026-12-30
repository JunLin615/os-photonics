"""Analytic unequal-power control and a frozen noisy conditional sign."""
from os_photonics.utilities import guide
from os_photonics.slit_monitor import ratio,solve

q = guide("slit_monitor")["example"]
monitor = q["monitor"]
# Amplitude ratio 1.2, sampled power response 0.5, 2:1 detector efficiency,
# threefold source change and stable unequal dark rates.
n = 10**9
test = dict(monitor,direct=[2*n+100,720000000+200],swapped=[4320000000+100,3*n+200],
            dark=[1000,2000],power_response=[.5,.5])
lo,hi = ratio(**test)["amplitude_ratio"]
assert 1.199<lo<1.2<hi<1.201
assert ratio(**dict(test,stable_detectors=False))["status"]=="unresolved"
assert ratio(**dict(test,direct=[0,0]))["status"]=="incompatible"
assert ratio(**dict(test,direct=[100,200]))["status"]=="unresolved"
try:
    solve(**dict(q,alpha=.02))
except ValueError:
    pass
else:
    raise AssertionError("overspent risk")
r = solve(**q)
assert r["receiver"]["sign"]=="negative"
assert 5.26e-6<r["amplitude_error"]<5.27e-6
wide = solve(**dict(q,monitor=dict(monitor,power_response=[.999,1.001])))
assert wide["receiver"]["sign"]=="unresolved"
