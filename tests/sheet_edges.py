"""Independent polar-angle and hyperbolic-angle reaction for two strips."""
from math import pi,sin,cos,sinh,cosh,asinh
from cmath import exp
import numpy as np
from scipy.integrate import quad
from os_photonics.sheet_edges import solve, refine
from os_photonics.utilities import guide

case = guide("sheet_edges")["example"]
k = 2*pi/600
def angular(rho):
    def integrand(a):
        x,y = rho*cos(a),rho*sin(a)
        t = k*120*x
        triangle = 2*(1-cos(t))/t**2 if abs(t)>.001 else 1-t*t/12+t**4/360
        b = k*60*y
        return (1-x*x)*(triangle*sin(b)/b)**2
    return 4*quad(integrand,0,pi/2)[0]

def reaction(z):
    far = quad(lambda a:sin(a)*angular(sin(a))*exp(1j*k*z*cos(a)),
               0,pi/2,complex_func=True)[0]
    near = quad(lambda a:cosh(a)*angular(cosh(a))*exp(-k*z*sinh(a)).real,
                0,asinh(5))[0]
    return 376.730313/2*(120/600)**2*(far-1j*near)

a,b = (200+20j)*2/3+reaction(0),reaction(150)
currents = np.array([a-1j*b,1j*a-b])/(a*a-b*b)
r = solve(**case)
print(currents,r["absorbed_W"],r["outgoing_W"])
for sheet,current in zip(r["sheets"],currents):
    assert sheet["missing_axes"]==[1]
    np.testing.assert_allclose(complex(*sheet["current_A_m"][0]),current,rtol=1e-9)
    np.testing.assert_allclose(sheet["absorbed_W"],.5e-18*120**2*200*2/3*abs(current)**2,rtol=1e-9)
reverse = solve(**dict(case,waves=[dict(case["waves"][0],side="back")]))
np.testing.assert_allclose(reverse["outgoing_W"]["front"],r["outgoing_W"]["back"],rtol=1e-12)
mesh = [[[100,0],[250,10],None],[[150,0],[230,-20],[180,0]]]
job = dict(case,sheets=case["sheets"]+[dict(case["sheets"][0],pitch_nm=[80,90],
           offset_nm=[30,-40,210],impedance_ohm=mesh)],
           waves=case["waves"]+[dict(side="back",k_uv=[.3,.4],E_uv_V_m=[[0,.8],[.2,.1]])])
out = solve(**job)
assert abs(out["balance_W"])<1e-12*out["absorbed_W"]
last = out["sheets"][-1]
assert last["missing_axes"]==[] and last["cell_absorbed_W"][0][2]==0
np.testing.assert_allclose(last["heat"]["points_m"][0],np.array([70,5,210])*1e-9,atol=1e-20)
settings = dict(factor=2,quadrature=dict(radial_nodes=40,azimuth_nodes=80,evanescent_limit=8))
audit = refine(request=job,**settings,tolerance_W=0)
print(audit["changes"])
assert audit["status"]=="unresolved" and all(s["heat"] is None for s in audit["fine"]["sheets"])
assert refine(request=dict(job,max_unknowns=10),**settings,tolerance_W=0)["stage"]=="mesh"
assert refine(request=job,**settings,tolerance_W=1e-14)["status"]=="within_tolerance"
