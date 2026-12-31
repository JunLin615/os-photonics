"""Synthetic tensor work, rotated mesh, oblique interface and dipole radiation."""
import json
import numpy as np
from os_photonics import tetra_mesh, tetra_wave, tetra_radiation

Z = 4e-7*np.pi*299792458
k = 2*np.pi/600


def pair(a):
    a = np.asarray(a)
    return np.stack((a.real, a.imag), axis=-1).tolist()


def read(a):
    return np.array(a) @ [1, 1j]


def box(n):
    axis = np.linspace(-120,120,2*n+1).tolist()
    return tetra_mesh.box(axes_nm=[axis]*3,
                          regions=[[["a"]*n+["b"]*n]*(2*n)]*(2*n))


mesh = box(1)
count = len(mesh["regions"])
ports = dict.fromkeys(mesh["boundaries"], 1)
eps = np.array([[2+.3j, .2j, 0], [-.1j, 3+.1j, 0], [0,0,1+.1j]])
mu = np.array([[1+.2j, .2, 0], [.2, 2+.3j, 0], [0,0,1+.1j]])
target = np.array([1+2j, .3j, 1.])
fixed = dict(mesh=mesh, wavelength_nm=600, epsilon_r=[pair(eps)]*count,
             mu_r=[pair(mu)]*count, boundaries=dict.fromkeys(ports, "pmc"))
j = 1j*k*1e9/Z*(eps@target)
run = tetra_wave.prepare(**fixed)
for a in (1, -2j):
    result = run(current_A_m2=[pair(j*a)]*count)
    assert abs(read(result["field_V_m"])-a*target).max() < 1e-12
    exact = abs(a)**2*k*1e9/(2*Z)*np.vdot(target, eps@target).imag*(240e-9)**3
    assert abs(sum(result["electric_W"])/exact-1) < 1e-12

for bad in (dict(mu_r=[[0,0]]*count), dict(epsilon_r=[pair(eps.conj())]*count),
            dict(mu_r=[pair(np.array([[1,2,0],[0,1,0],[0,0,1]]))]*count)):
    with np.testing.assert_raises(ValueError):
        tetra_wave.prepare(**{**fixed, **bad})

R = np.array([[.6,0,-.8],[0,1,0],[.8,0,.6]])
def rotated(r):
    moved = dict(mesh, vertices_nm=(np.array(mesh["vertices_nm"])@r.T).tolist())
    wave = tetra_wave.solve(mesh=moved, wavelength_nm=600, boundaries=ports,
        epsilon_r=[pair(r@eps@r.T)]*count, mu_r=[pair(r@mu@r.T)]*count,
        current_A_m2=[pair(r@j)]*count, absorber_regions=["b"])
    for name in ("electric_W","magnetic_W","physical_W","absorber_W"):
        assert sum(wave[name]) > 0
    assert abs(wave["residual_W"]) < wave["input_W"]*1e-12
    assert abs(sum(wave["absorber_W"])+sum(wave["physical_W"])-sum(wave["absorbed_W"])) < 1e-28
    rad = tetra_radiation.solve(mesh=moved,wave=wave,points_nm=[r@[800,50,10]],
                                 directions=[r@[1,2,3]],regions=["a"])
    return wave, rad

base, first = rotated(np.eye(3))
other, second = rotated(R)
np.testing.assert_allclose(read(base["edge_V"]), read(other["edge_V"]), atol=1e-19, rtol=1e-12)
for key, field in (("near","field_V_m"), ("far","field_V")):
    np.testing.assert_allclose(R@read(first[key][0][field]), read(second[key][0][field]),
                               rtol=1e-11)

# Exact TE solution across z=0, vacuum to n=1.5 at 30 degrees.
def interface(p):
    x, y, z = p.T
    u, v = np.sqrt(.75), np.sqrt(2.)
    r = (u-v)/(u+v)
    forward = np.exp(1j*k*(.5*x+u*z))
    back = r*np.exp(1j*k*(.5*x-u*z))
    transmitted = (1+r)*np.exp(1j*k*(.5*x+v*z))
    ey = np.where(z<0,forward+back,transmitted)
    hx = np.where(z<0,u*(back-forward),-v*transmitted)
    return np.stack([0*x,ey,0*x],axis=1), np.stack([hx,0*x,.5*ey],axis=1)


previous = np.inf
for n in (1,2,3):
    mesh = box(n)
    vertices = np.array(mesh["vertices_nm"])
    drive = {}
    for name, faces in mesh["boundaries"].items():
        normal = np.eye(3)["xyz".index(name[0])]*(1 if name.endswith("max") else -1)
        e,h = interface(vertices[faces].mean(axis=1))
        drive[name] = pair(.5*(e-np.cross(h,normal)))
    wave = tetra_wave.solve(mesh=mesh,wavelength_nm=600,boundaries=ports,
        epsilon_r=[[1 if a=="a" else 2.25,0] for a in mesh["regions"]], incident_V_m=drive)
    exact,_ = interface(vertices[mesh["tetrahedra"]].mean(axis=1))
    err = np.linalg.norm(exact-read(wave["field_V_m"]))/np.linalg.norm(exact)
    print("interface", n,err,wave["residual_W"])
    assert err < previous and abs(wave["residual_W"]) < wave["input_W"]*1e-11
    previous = err
assert previous < .16

# x-oriented electric dipole at origin with r E_x exp(-ikr) = 1 V in equator.
def dipole(x):
    r = np.linalg.norm(x,axis=1,keepdims=True)
    u = x/r
    p = np.array([1,0,0])
    amplitude = np.exp(1j*k*r)/(r*1e-9)
    kr = k*r
    e = amplitude*((p-u*u[:, :1])+(3*u*u[:, :1]-p)*(1/kr**2-1j/kr))
    h = amplitude/Z*np.cross(u,p)*(1+1j/kr)
    return e,h


previous = np.inf
for n in (1,2,4):
    mesh = box(n)
    tri = np.array(mesh["vertices_nm"])[sum(mesh["boundaries"].values(),[])]
    e,h = dipole(tri.mean(axis=1))
    p = np.array([[300,20,500]])
    report = tetra_radiation.project(triangles_nm=tri,wavelength_nm=600,
        field_V_m=pair(e),magnetic_A_m=pair(h),points_nm=p,directions=[[0,0,1]])
    json.dumps(report,allow_nan=False)
    near,far = report["near"][0],report["far"][0]
    en,hn = dipole(p)
    error = max(np.linalg.norm(read(near["field_V_m"])-en)/np.linalg.norm(en),
                np.linalg.norm(read(near["magnetic_A_m"])-hn)/np.linalg.norm(hn),
                np.linalg.norm(read(far["field_V"])-[1,0,0]),
                np.linalg.norm(Z*read(far["magnetic_A"])-[0,1,0]),
                abs(far["W_sr"]*2*Z-1))
    print("dipole", n,error)
    assert error < previous
    previous = error
assert previous < .02
