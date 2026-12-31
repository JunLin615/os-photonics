"""Independent angular Airy integral, bilateral phase and finite-beam balance."""
import numpy as np
from scipy.integrate import quad
from os_photonics.sheet_edges import solve
from os_photonics.utilities import guide

job = guide("sheet_edges")["example"]
del job["waves"]
beam = dict(side="front",na=.85,radius_nm=450,center_nm=[120,60,0],E_uv_V_m=[[1,0],[0,0]])
job.update(beams=[beam],media_n=[1,2,1.5],gap_k=[.2],collection_na=dict(front=.5,back=1.5))
a = solve(**job)
k = 2*np.pi/600
def density(r,channel):
    n = np.array([1,2+.2j,1.5])
    q = np.sqrt(n*n-r*r)
    phase = np.exp(1j*k*q[1]*150)
    power = 0.
    for u,v,w in (q,n*n/q):
        x,y = (u-v)/(u+v),(v-w)/(v+w)
        denom = 1+x*y*phase**2
        refl = (x+y*phase**2)/denom
        trans = (1+x)*(1+y)*phase/denom
        power += [u.real,u.real*abs(refl)**2,w.real*abs(trans)**2][channel]
    return .25*power/376.730313*(np.pi*450**2)**2*np.exp(-.5*(450*k*r)**2)*r*k*k/(2*np.pi)
for i,(x,limit) in enumerate([(a["incident_W"],.85),(a["background"]["collected_W"]["front"],.5),
                               (a["background"]["outgoing_W"]["back"],.85)]):
    np.testing.assert_allclose(x,quad(density,0,limit,args=(i,))[0]*1e-18,rtol=1e-11)
assert a["cross"]["gap_loss_W"][0]<0
assert solve(**job,max_angular_samples=a["angular_samples"]-1)["reason"]=="max_angular_samples"
for sign in (-1,1):
    other = dict(beam,side="back",center_nm=[90,0,180],E_uv_V_m=[[0,sign],[.5,0]])
    b = solve(**dict(job,beams=[beam,other]),iteration=dict(restart=2,cycles=3,rtol=1e-10))
    for r in (a,b):
        assert abs(r["total_balance_W"])<1e-11*r["incident_W"]
        for key,values in r["total"].items():
            scattered = r["gap_scattered_loss_W" if key=="gap_loss_W" else key]
            for i in (values if isinstance(values,dict) else range(len(values))):
                np.testing.assert_allclose(values[i],scattered[i]+r["cross"][key][i]+r["background"][key][i],
                                           rtol=1e-11)
    print(b["incident_W"],b["total"],b["total_balance_W"])
    if sign==-1:
        first = b["absorbed_W"]
    else:
        assert abs(b["absorbed_W"]-first)>.01*first
print(a["incident_W"],a["background"],a["cross"],a["total"])
