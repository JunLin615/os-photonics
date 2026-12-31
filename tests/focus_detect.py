"""Unit-flux mode selection, including signed reflected TM and cell interference."""
import numpy as np
from os_photonics.focus_loss import solve
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
p = case["glass_pupil"]
p.update(radial=28,azimuth=20,na=.85)
receiver = dict(side="front",jones=case["jones"],na=p["na"],inner_na=p["inner_na"])
mode = dict(amplitude=[1,0],offset_nm=[0,0,-130])
matched = dict(receiver,modes=[mode])
dark = dict(matched,jones=[[.8,0],[0,-.6]])
same = dict(case,host_n=1.5,support_layers=[dict(n=1.5,thickness_nm=130)])
result = solve(**same,receivers=[matched,dark])
a,b = result["receivers"]
assert result["status"]=="computed"
assert abs(complex(*a["total_sqrt_W"])-p["power_W"]**.5)<1e-13
assert b["total_W"]<1e-30

# Rear receiver observes a single dielectric interface at the rear plane.
# Equal s/p weights under the azimuthal integral with opposite radial E signs.
rear = dict(receiver,side="rear")
out = solve(**dict(case,support_layers=[dict(n=1,thickness_nm=130)]),receivers=[rear])
x,g = np.polynomial.legendre.leggauss(80)
u0,u1 = (np.sqrt(1-(n/1.5)**2) for n in (.85,.2))
v = 1.5*(u0+(u1-u0)*(x+1)/2)
w = np.sqrt(1-1.5**2+v*v)
expected = g@((v-w)/(v+w)-(v-2.25*w)/(v+2.25*w))/4
assert abs(complex(*out["receivers"][0]["total_sqrt_W"])/p["power_W"]**.5-expected)<1e-13

device = dict(cells=[dict(n=[1.6,.07],center_nm=[7,0,30])],pitch_nm=30)
for r in (rear,receiver):
    shifted = dict(r,modes=[dict(mode,amplitude=[0,1])])
    baseline = solve(**case,receivers=[r])["receivers"][0]
    out = solve(**case,**device,receivers=[r,shifted,matched])
    assert out["status"]=="computed"
    a,b,c = out["receivers"]
    assert abs(complex(*a["empty_sqrt_W"])-complex(*baseline["total_sqrt_W"]))<1e-16
    assert abs(complex(*a["scattered_sqrt_W"]))>1e-7
    z = complex(*a["total_sqrt_W"])
    assert abs(z-complex(*a["empty_sqrt_W"])-complex(*a["scattered_sqrt_W"]))<1e-16
    assert a["total_W"]<=out["reflected_W" if r==rear else "transmitted_W"]
    if r==receiver:
        assert abs(complex(*b["total_sqrt_W"])+1j*complex(*c["total_sqrt_W"]))<1e-15
    print(r["side"],z,a["total_W"])
