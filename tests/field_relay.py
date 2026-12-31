from cmath import exp
from math import tau, sqrt
from os_photonics.field_relay import solve
from os_photonics.utilities import guide
from os_photonics import solve as kernel

case = guide("field_relay")["example"]
for pol in ("ex", "ey"):
    plane = case["plane"].copy()
    if pol == "ey":
        plane["ex"], plane["ey"] = plane["ey"], plane["ex"]
    r = solve(**dict(case, plane=plane, phase_rad=.4))
    out = r["output"]
    assert kernel(r["request"])["result"] == out
    assert r["coverage"] == 1
    assert abs(out["diagnostics"]["incident"]["forward_W"]/r["input"]["forward_W"]-1) < 1e-12
    c1, c2 = [sqrt(1-(500/d)**2) for d in (1200, 2400)]
    gain = (c1/c2)**(.5 if pol == "ey" else -.5)
    for j, z in enumerate(out[pol][1]):
        phase = .4+tau*((j*300-150)/2400+125*c2/500)
        assert abs(complex(*z)-gain/2*exp(1j*phase)) < 1e-12

shift = dict(case, origin_nm=[300,0])
r = solve(**shift)
assert r["coverage"] == .75 and r["output"] is None
r = solve(**shift, periodic_extension=True)
assert abs(complex(*r["output"]["ex"][0][0])/complex(*solve(**case)["output"]["ex"][0][0])+1j) < 1e-12
plane = dict(field=case["plane"]["ex"], dx_nm=300, dy_nm=200, wavelength_nm=500)
r = solve(**dict(case, plane=plane, shape=[1,1], dx_nm=2400, dy_nm=400, target_origin_nm=[900,0]))
assert abs(r["rejected_transverse_mean_square"]["outside_target_band"]-1) < 1e-12
assert abs(complex(*r["output"]["field"][0][0])) < 1e-12
