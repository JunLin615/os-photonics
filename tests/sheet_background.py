"""Single-interface Fresnel radiation, homogeneous limit and layered reversal."""
import numpy as np
from scipy.integrate import dblquad
from os_photonics.sheet_edges import solve, refine
from os_photonics.utilities import guide

case = guide("sheet_edges")["example"]
base = solve(**case)
r = solve(**case,media_n=[1,1,1],collection_na=dict(front=0,back=1))
for key in ("absorbed_W","scattered_W","extracted_W"):
    np.testing.assert_allclose(r[key],base[key],rtol=1e-12)
assert r["collected_W"]==dict(front=0,back=r["outgoing_W"]["back"])

# Single x rooftop on glass. Use polar emission angle in air and
# image factor (1+r) times the homogeneous dipole angular pattern.
na = .7
glass = solve(**dict(case,sheets=case["sheets"][:1]),media_n=[1,1.5],collection_na=dict(front=na))
j = complex(*glass["sheets"][0]["current_A_m"][0])
def pattern(phi,theta):
    c,s = np.cos(theta),np.sin(theta)
    h = np.sqrt(1.5**2-s*s)
    rs = (c-h)/(c+h)
    rp = (h-2.25*c)/(h+2.25*c)
    x,y = np.cos(phi),np.sin(phi)
    shape = np.sinc(.2*s*x)**2*np.sinc(.2*s*y)
    return s*shape**2*(y*y*(1+rs)**2+x*x*c*c*(1+rp)**2)
integral = dblquad(pattern,0,np.arcsin(na),0,2*np.pi)[0]
power = 376.730313/8*abs(j*120**2/600)**2*1e-18*integral
print(power)
np.testing.assert_allclose(glass["collected_W"]["front"],power,rtol=1e-11)

job = dict(case,media_n=[1,1.25,1.5],collection_na=dict(front=.6,back=1))
out = solve(**job)
print(out["absorbed_W"],out["collected_W"])
assert abs(out["balance_W"])<1e-12*out["absorbed_W"]
# Mirror geometry around z=0, preserving the incident-side direction cosines.
reverse = solve(**dict(job,media_n=[1.5,1.25,1],n=1.5,collection_na=dict(front=1,back=.6),
    sheets=[dict(s,offset_nm=[0,0,-s["offset_nm"][2]]) for s in reversed(job["sheets"])],
    waves=[dict(case["waves"][0],side="back")]))
np.testing.assert_allclose(out["collected_W"]["front"],reverse["collected_W"]["back"],rtol=1e-11)
a = refine(request=dict(job,radial_nodes=6,azimuth_nodes=8),factor=2,
           quadrature=dict(radial_nodes=8,azimuth_nodes=12,evanescent_limit=6),tolerance_W=0)
assert a["status"]=="unresolved" and a["changes"]["mesh"]["collected_back_W"]!=0
for bad in (dict(media_n=[1,2,1]),dict(collection_na=dict(front=1.1))):
    with np.testing.assert_raises(ValueError):
        solve(**dict(job,**bad))
