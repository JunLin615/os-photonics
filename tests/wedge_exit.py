"""Independent integration of steered and diffracted transmitted waves."""
from os_photonics import wedge
from os_photonics.utilities import guide
import numpy as np

job = guide("wedge")["example"]
beam = dict(job["beams"][0],x_nm=8000)
slit = [-11000,40000]
job.update(beams=[beam],wedge_deg=7,substrate_n=1,returns=1,slit_T_nm=slit,samples=128)
mask = dict(source="synthetic",distance_nm=45000,terms=[
    dict(gradient_rad_nm=.001,coefficient=[.5,0]),
    dict(gradient_rad_nm=-.001,coefficient=[0,.5])])
u,w = np.polynomial.legendre.leggauss(128)
alpha = np.radians(7)
k = 2*np.pi/532
kx = k*np.sin(np.radians(12))+8*u/30000
kz = np.sqrt(k*k-kx*kx)
dk = 8*w/30000
a = np.exp(-16*u*u)
a = a*np.sqrt(.0005/np.sum(a*a*dk))*np.exp(1j*(60000*kz-8000*kx))
normal = kz*np.cos(alpha)-kx*np.sin(alpha)
s = sum(slit)/2+u*(slit[1]-slit[0])/2
for pol in ("s","p"):
    beam["polarization"] = pol
    E = H = 0
    for term in mask["terms"]:
        h = kx*np.cos(alpha)+kz*np.sin(alpha)+term["gradient_rad_nm"]
        q = np.sqrt(k*k-h*h)
        field = np.exp(1j*(np.outer(s,h)+45000*q))*complex(*term["coefficient"])
        adm = q/k if pol=="s" else k/q
        E += field@(a*dk*np.sqrt(normal/kz/adm))
        H += field@(a*dk*np.sqrt(normal/kz*adm))
    ref = (E*H.conj()).real@w*(slit[1]-slit[0])/(4*np.pi)
    result = wedge.solve(**job,exit_mask=mask)
    print(pol,ref,result["status"])
    for case in result["cases"]:
        assert abs(case["slit_T_W"]-ref)<1e-13
        assert case["slit_R_W"]<1e-23
    assert abs(wedge.solve(**job)["cases"][0]["slit_T_W"]-ref)>1e-5
for term in [dict(gradient_rad_nm=.02,coefficient=[1,0]),dict(gradient_rad_nm=0,coefficient=[1,.1])]:
    with np.testing.assert_raises(ValueError):
        wedge.solve(**job,exit_mask=dict(mask,terms=[term]))
