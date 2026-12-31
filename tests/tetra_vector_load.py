"""Installed open cascade against uniform extension and scalar TE matching."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import tetra_vector as tv


def section(n=1.5,width=750,decay=4):
    return dict(rectangle=dict(width_nm=width,height_nm=325,cells_xy=[8,3]),
                frequency_Hz=200e12,count=4,n=n,evanescent_count=decay)


def pairs(v):
    return np.array(v)@[1,1j]


lead = section(width=1250)
load = dict(exterior_n=1.2)
drive = [[1,.1],[.4,-.2]]
d = 211
q = dict(sections=[lead,lead],lengths_nm=[d],radiation=load,incident_sqrt_W=drive)
raw = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.tetra_vector",
                               "--cascade"],input=json.dumps(q).encode())
chain = json.loads(raw)
p = np.exp(1j*d*np.array(tv.modes(**lead)["beta_rad_nm"]))
advanced = p*pairs(drive)
end = tv.radiate(section=lead,**load,incident_sqrt_W=np.stack([advanced.real,advanced.imag],1))
np.testing.assert_allclose(pairs(chain["S"]),p[:,None]*pairs(end["S"])*p,atol=1.e-10,rtol=0)
assert abs(chain["radiated_W"]-end["radiated_W"]) < 1.e-10
assert chain["channel_counts"] == [2,0]
assert chain["unitarity_error"] < 1.e-10 and chain["reciprocity_error"] < 1.e-10
term = chain["radiation"]
assert term["field"]["z_nm"] == d
assert abs(term["guide_imag_W"]-term["exterior_evanescent_imag_W"]) < 1.e-10
print("uniform",chain["reflected_W"],chain["radiated_W"],chain["balance_W"])

# Obtain the single-pattern admittance from an independent direct end solve.
# Use continuous beta, alpha and transfer Ey,Hx through a below-cutoff slab.
lead = section(decay=0)
cut = section(.8,decay=1)
drive = [[1,0]]
r = pairs(tv.radiate(section=lead,**load,incident_sqrt_W=drive)["S"])[0,0]
k = 2*np.pi*200e12*1e-9/299792458
beta = np.sqrt((1.5*k)**2-(np.pi/750)**2)
alpha = np.sqrt((np.pi/750)**2-(.8*k)**2)
Y = beta*(1-r)/(1+r)
a = 1j*alpha
t = np.tanh(alpha*d)
yin = a*(Y+a*t)/(a+Y*t)
expected = (beta-yin)/(beta+yin)
q = dict(sections=[lead,cut],lengths_nm=[d],radiation=load,incident_sqrt_W=drive)
barrier = tv.cascade(**q)
term = barrier["radiation"]
print("cutoff",pairs(barrier["S"])[0,0],expected,term["evanescent_net_W"])
assert abs(pairs(barrier["S"])[0,0]-expected) < .01
assert term["propagating_net_W"] == 0 and term["evanescent_net_W"] > .01
assert abs(term["evanescent_net_W"]-barrier["radiated_W"]) < 1.e-10
assert abs(term["guide_imag_W"]-term["exterior_evanescent_imag_W"]) < 1.e-10
assert abs(barrier["balance_W"]) < 1.e-10
thick = tv.cascade(**dict(q,lengths_nm=[1.e6]))
assert thick["radiated_W"] == 0 and abs(thick["balance_W"]) < 1.e-10
for changes in [dict(lengths_nm=[]),dict(sections=[cut,lead]),dict(lengths_nm=[-1])]:
    with np.testing.assert_raises(ValueError):
        tv.cascade(**dict(q,**changes))
