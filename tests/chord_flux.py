"""Aperiodic spectral product versus analytic pair integrals."""
import numpy as np
from os_photonics.chord_flux import integrate

rng = np.random.default_rng(671)
u, v = np.array([-.33,-.02,.1,.43]), np.array([-.35,.1,.2])
f = rng.normal(size=(4,3,4))+1j*rng.normal(size=(4,3,4))
x,y = np.meshgrid(u,v,indexing="ij")
dx,dy = [np.subtract.outer(a.ravel(),a.ravel()) for a in (x,y)]
ex,ey,hx,hy = f.reshape(-1,4).T
cross = np.outer(ex,hy.conj())-np.outer(ey,hx.conj())
for angle in (0.,np.pi/2,.35,-1.4,2.8,np.pi/4):
    c,s = np.cos(angle),np.sin(angle)
    expected = np.sum(cross*np.exp(2j*np.pi*(dx*300-dy*123)/500)
                      *np.sinc((dx*c+dy*s)*2)*np.sinc((dy*c-dx*s)*1.6)).real*800000
    value = integrate(wavelength_nm=500,u=u,v=v,amplitudes=f,center_nm=[300,-123],
                      size_nm=[1000,800],angle_rad=angle,panel_nm=200,order=12)
    assert np.isclose(value,expected,rtol=1e-11)
