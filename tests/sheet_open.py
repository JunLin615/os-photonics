"""Scalar reaction integral for one square hat, then a finite asymmetric patch."""
from math import pi,sin,cos,sinh,cosh,asinh
from scipy.integrate import quad
import numpy as np
from os_photonics.sheet_open import solve
from os_photonics.utilities import guide

case = guide("sheet_open")["example"]
d = 120
k = 2*pi/600
# Integrate spherical polar angles directly. For the symmetric hat the
# azimuthal mean of the xx projector is 1-rho²/2 after weighting.
def angular(rho):
    def hat(t):
        return 2*(1-cos(t))/t**2 if abs(t)>.001 else 1-t*t/12+t**4/360
    def integrand(a):
        return (hat(k*d*rho*cos(a))*hat(k*d*rho*sin(a)))**2
    return 4*(1-rho*rho/2)*quad(integrand,0,pi/2,epsabs=1e-11)[0]

far = quad(lambda a:sin(a)*angular(sin(a)),0,pi/2)[0]
near = quad(lambda a:cosh(a)*angular(cosh(a)),0,asinh(5))[0]
scale = 376.730313/2*(d/600)**2
current = 1/((200+20j)*4/9+scale*(far-1j*near))
out = solve(**case)
print(current,out["absorbed_W"],out["scattered_W"],out["balance_W"])
np.testing.assert_allclose(complex(*out["current_A_m"][0][0]),current,rtol=1e-9)
np.testing.assert_allclose(out["absorbed_W"],.5e-18*200*d*d*4/9*abs(current)**2,rtol=1e-9)
np.testing.assert_allclose(out["scattered_W"],.5e-18*d*d*scale*far*abs(current)**2,rtol=1e-9)
opposite = dict(side="back",k_uv=[0,0],E_uv_V_m=[[-1,0],[0,0]])
assert solve(**dict(case,waves=case["waves"]+[opposite]))["absorbed_W"]==0
mesh = [[[120+20*i,10*j] for i in range(5)] for j in range(4)]
mesh[0][0] = None
oblique = dict(opposite,k_uv=[.4,-.3],E_uv_V_m=[[.3,.2],[0,.7]])
job = dict(case,impedance_ohm=mesh,waves=case["waves"]+[oblique])
for cutoff in (5,10,20):
    r = solve(**dict(job,evanescent_limit=cutoff,radial_nodes=6*cutoff,azimuth_nodes=12*cutoff))
    print(cutoff,r["absorbed_W"],r["balance_W"])
    assert abs(r["balance_W"])<1e-12*r["extracted_W"]
    assert len(r["heat"]["points_m"])==19 and r["cell_absorbed_W"][0][0]==0
    assert abs(r["heat"]["total_W"]-.8*r["absorbed_W"])<1e-12*r["absorbed_W"]

from os_photonics.sheet_open import refine
settings = dict(request=case,factor=2,quadrature=dict(radial_nodes=40,azimuth_nodes=80,evanescent_limit=8))
audit = refine(**settings,tolerance_W=0)
print(audit["changes"])
assert audit["status"]=="unresolved" and audit["fine"]["heat"] is None
assert audit["changes"]["mesh"]["cell_l1_W"]>audit["changes"]["cutoff"]["cell_l1_W"]
assert refine(**settings,tolerance_W=1e-15)["fine"]["heat"] is not None
