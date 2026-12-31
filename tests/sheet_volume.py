"""On-axis polarized Gaussian background from independent Airy integration."""
import numpy as np
from scipy.integrate import quad
from os_photonics.sheet_edges import solve
from os_photonics.utilities import guide

job = guide("sheet_edges")["example"]
del job["waves"]
beam = dict(side="front",na=.85,radius_nm=450,center_nm=[0,0,0],E_uv_V_m=[[1,0],[0,0]])
window = dict(gap=0,source="synthetic",heat_fraction=.6,shape_xyz=[3,1,3],
              corner_nm=[-90,-30,0],pitch_nm=[60,60,50])
job.update(beams=[beam],media_n=[1,2,1.5],gap_k=[.2],gap_window=window)
a = solve(**job)
v = a["gap_window"]
k = 2*np.pi/600
n = np.array([1,2+.2j,1.5])
def airy(r,z):
    q = np.sqrt(n*n-r*r)
    p = np.exp(1j*k*q[1]*150)
    field = 0j
    for u,h,w in (q,n*n/q):
        x,y = (u-h)/(u+h),(h-w)/(h+w)
        phase = np.exp(1j*k*q[1]*z)
        field += (1+x)*(phase+y*p*p/phase)/(1+x*y*p*p)
    return field*.5*np.pi*450**2*np.exp(-(.5*450*k*r)**2)*r*k*k/(2*np.pi)
for i,z in enumerate([25,75,125]):
    field = sum(c*quad(lambda r:part(airy(r,z)),0,.85)[0] for c,part in [(1,np.real),(1j,np.imag)])
    ref = .5*k*(n[1]**2).imag/376.730313*abs(field)**2*60**2*50*1e-18
    np.testing.assert_allclose(v["background_W"][1+3*i],ref,rtol=1e-11)
np.testing.assert_allclose(np.sum([v[k+"_W"] for k in ("background","scattered","cross")],axis=0),v["total_W"])
np.testing.assert_allclose(v["heat"]["points_m"][4],[0,0,75e-9])
np.testing.assert_allclose(v["heat"]["total_W"],.6*sum(v["total_W"]))
assert 0<sum(v["total_W"])<a["total"]["gap_loss_W"][0]
print(v["heat"]["total_W"],a["total"]["gap_loss_W"])
with np.testing.assert_raises(ValueError):
    solve(**dict(job,gap_window=dict(window,shape_xyz=[3,1,4])))
