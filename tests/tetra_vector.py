"""Mixed vector modes against PEC spectra and independent flux integrals."""
import json
import subprocess
import sys
from os_photonics import tetra_vector as tv, tetra_mesh
import numpy as np, math
from scipy.optimize import brentq

def box(nx,ny,width,height,core=False, side="zmin"):
    mesh = tetra_mesh.box(axes_nm=[[i*width/nx for i in range(nx+1)],
                                    [i*height/ny for i in range(ny+1)],[0,10]],
             regions=[[["core" if core and nx//4<=i<3*nx//4 else "glass"]
                       for j in range(ny)] for i in range(nx)])
    return tv.modes(mesh=mesh,boundary=side,frequency_Hz=200.e12,
                    n=dict(glass=1.5,core=1.54),count=5)
k = 2*math.pi*200.e12*1.e-9/299792458
V = 2000*k*math.sqrt(1.54**2-1.5**2)
def mismatch(u):
    w = math.sqrt(V**2-u**2)
    return u*math.tan(u)-w/math.tanh(w)
u0 = brentq(mismatch,0,math.pi/2-1.e-9)
target = math.sqrt(1.54**2-(u0/(2000*k))**2)
slabs = [box(nx,2,8000,400,True) for nx in (8,16,32)]
values = [b["neff"][0] for b in slabs]
print("TE slab",values,target,slabs[-1]["nonreal_neff_squared"])
assert values[0] < values[1] < values[2] < target and target-values[-1] < .00003

# TE10, TE01, and the TE11/TM11 doublet for the finite PEC box.
exact = [math.sqrt(1.5**2-(math.pi/k)**2*((i/2000)**2+(j/1200)**2))
         for i,j in [(1,0),(0,1),(1,1),(1,1),(2,0)]]
boxes = [box(nx,nx*3//5,2000,1200) for nx in (5,10,15)]
b = boxes[-1]
print("PEC box",b["neff"],exact)
assert max(abs(np.array(b["neff"])-exact)) < .004
assert boxes[0]["neff"][0] > boxes[1]["neff"][0] > b["neff"][0] > exact[0]
assert np.max(abs(np.array(b["E_V_m"])[:,:,2])) > 1.e5

# Propagate both ways from a common plane. Check net power independently
# using mid-edge quadrature on the signed Poynting vector.
a = [[1,2],[0,.2],[.3,.5],[.1,.5],[.2,.8]]
c = [[0,.1],[1,0],[.9,0],[.3,.1],[0,.1]]
dz = 719.
field = tv.synthesize(basis=b,forward_sqrt_W=a,backward_sqrt_W=c,dz_nm=dz)
xy = np.asarray(b["vertices_nm"])[b["triangles"]]
area = abs(np.linalg.det(xy[:,1:]-xy[:,:1]))*5.e-19
def mid(key):
    t = np.asarray(field[key]) @ [1,1j]
    return (t+np.roll(t,1,axis=1))/2
flux = area @ np.cross(mid("E_V_m"),mid("H_A_m").conj())[:,:,2].real.mean(axis=1)/2
r = tv.project(field=field,basis=b)
print("signed flux",flux,r["retained_net_W"])
np.testing.assert_allclose([flux,r["retained_net_W"]],4.39,atol=1.e-10,rtol=0)
for key,v,sign in [("forward_sqrt_W",a,1),("backward_sqrt_W",c,-1)]:
    phase = np.exp(1j*sign*dz*k*np.array(b["neff"]))
    np.testing.assert_allclose(np.array(r[key]) @ [1,1j],
                               phase*(np.array(v) @ [1,1j]),atol=1.e-10,rtol=0)

# Analytic TE10 launched at phase +i. Sample on a distinct mesh and check
# impedance and direction without using the computed magnetic field.
src = box(12,2,2000,1200,side="zmax")
x = np.asarray(src["vertices_nm"])[src["triangles"],0]
Y = exact[0]/(4.e-7*math.pi*299792458)
ey = 2*np.sin(math.pi*x/2000)/math.sqrt(2000*1200*1.e-18*Y)
E = np.zeros((*x.shape,3,2))
H = np.zeros_like(E)
E[:,:,1,1], H[:,:,0,1] = ey,-Y*ey
src.update(E_V_m=E.tolist(),H_A_m=H.tolist())
r = tv.project(field=src,basis=b)
print("analytic source",r["forward_sqrt_W"][0],r["backward_sqrt_W"][0])
assert abs(abs(r["forward_sqrt_W"][0][1])-1) < .01
assert abs(r["backward_sqrt_W"][0][1]) < .001
assert math.isclose(r["common_nm2"],2400000.)
src["frequency_Hz"] += 1.
try:
    tv.project(field=src,basis=b)
except ValueError:
    pass
else:
    raise AssertionError("frequency mismatch")

run = [sys.executable,"-BI","-m","os_photonics.tetra_vector"]
case = json.loads(subprocess.check_output(run+["--example"]))
assert json.loads(subprocess.check_output(run,input=json.dumps(case).encode()))["status"]=="computed"
assert tv.modes(**case,min_neff=2.)["status"]=="no_retained_mode"
