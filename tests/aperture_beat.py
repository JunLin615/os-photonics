"""Compare rolling aperture flux with sampled phasors at independently timed rows."""
from math import isclose,fsum
from cmath import exp,pi
from os_photonics.aperture_fringe import solve,expose,read
from os_photonics.utilities import guide

case = guide("aperture_fringe")["example"]
for path in case["paths"]:
    path["steps"][-1]["detector"].update(shape=[2,2])
gate = dict(start_s=-1e-12,duration_s=2e-12,row_delay_s=3e-12)
mono = solve(**case)
assert solve(**case,gate=gate)["observation"]["pixel_W"]==mono["observation"]["pixel_W"]
a,b = case["paths"]
b["plane"]["wavelength_nm"] = 500.1
case["coherence"] = [.6,.8]
out = solve(**case,gate=gate)
table = out["response"]
obs = out["observation"]
f = 299792458/(500.1e-9)-299792458/(500e-9)
assert isclose(obs["beat_Hz"],f,rel_tol=1e-11)
for j,row in enumerate(obs["pixel_W"]):
    n = 10000
    coeff = [(.6+.8j)*exp(-2j*pi*f*((3*j-1)+2*(k+.5)/n)*1e-12) for k in range(n)]
    for i,value in enumerate(row):
        dc = sum(g[j][i] for g in table["individual_W"])
        cross = complex(table["real_W"][j][i],-table["imag_W"][j][i])
        target = dc+fsum((cross*z).real for z in coeff)/n
        assert isclose(value,target,rel_tol=1e-8)
        assert obs["pixel_J"][j][i]==value*2e-12
full = expose(table,[1,0],start_s=0,duration_s=1/abs(obs["beat_Hz"]))
assert max(abs(x) for row in full["cross_W"] for x in row)<1e-33
print(obs["beat_Hz"],obs["active_J"],full["active_W"])
for bad in [lambda:read(table,[1,0]),lambda:expose(table,[1,0],start_s=0,duration_s=0)]:
    try:
        bad()
    except ValueError:
        continue
    raise AssertionError("invalid gate")
