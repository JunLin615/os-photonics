"""Synthetic PEC TE10 barrier, bilateral flux and transparent line controls."""
import json
import math
import subprocess
import sys
import numpy as np
from os_photonics import tetra_mesh, tetra_vector as tv


def spec(n, width=750, nx=12, ny=5, count=4):
    mesh = tetra_mesh.box(axes_nm=[[i*width/nx for i in range(nx+1)],
                                    [i*325/ny for i in range(ny+1)],[0,10]],
                          regions=[[["a"] for j in range(ny)] for i in range(nx)])
    return dict(mesh=mesh,boundary="zmin",frequency_Hz=200.e12,
                n={"a":n},count=5,evanescent_count=count)


def pairs(x):
    return np.array(x)@[1,1j]


def flux(field):
    xy = np.asarray(field["vertices_nm"])[field["triangles"]]
    area = abs(np.linalg.det(xy[:,1:]-xy[:,:1]))*5.e-19
    def mid(key):
        v = pairs(field[key])
        return (v+np.roll(v,1,axis=1))/2
    return area @ np.cross(mid("E_V_m"),mid("H_A_m").conj())[:,:,2].mean(axis=1)/2


k = 2*math.pi*200.e12*1.e-9/299792458
kc = math.pi/750
beta = math.sqrt((1.5*k)**2-kc**2)
alpha = math.sqrt(kc**2-(.8*k)**2)
lead,cut = spec(1.5),spec(.8)
for d in (0,320):
    line = tv.cascade(sections=[lead]*4,lengths_nm=[d*.75,d*.25])
    expected = np.array([[0.,1.],[1.,0.]])*np.exp(1j*beta*d)
    print("TE10 transparent",d,pairs(line["S"])[1,0],expected[1,0])
    np.testing.assert_allclose(pairs(line["S"]),expected,atol=.003 if d else 1.e-10)


# Continuity of Ey and its z derivative in a same-width dielectric barrier.
d = 370
t = 1/(math.cosh(alpha*d)+.5j*(alpha/beta-beta/alpha)*math.sinh(alpha*d))
r = -.5j*(alpha/beta+beta/alpha)*math.sinh(alpha*d)*t
drive = [[1,.2],[.1,-.3]]
case = dict(sections=[lead,cut,cut,lead],lengths_nm=[140,d-140],incident_sqrt_W=drive)
chain = tv.cascade(**case)
s = pairs(chain["S"])
print("TE10 tunneling",s[0],r,t)
np.testing.assert_allclose(s,[[r,t],[t,r]],atol=.004)
assert chain["mode_counts"][1] == [0,4]
assert chain["reciprocity_error"] < 1.e-10 and chain["unitarity_error"] < 1.e-10
assert chain["match_error"] < 1.e-10
through = abs(pairs(drive)[0])**2-abs((s@pairs(drive))[0])**2
assert abs(through) > .01
for seam,z in zip(chain["seams"],[0,140,d]):
    for side in ["left","right"]:
        f = seam[side]["field"]
        assert f["z_nm"] == z
        print(z,side,flux(f),through)
        assert abs(flux(f).real-through) < 1.e-10
single = tv.cascade(sections=[lead,cut,lead],lengths_nm=[d])
np.testing.assert_allclose(s,pairs(single["S"]),atol=1.e-10)
opaque = tv.cascade(sections=[lead,cut,lead],lengths_nm=[1.e6])
assert abs(pairs(opaque["S"])[1,0]) < 1.e-12

# Unequal trace and channel counts, actual installed JSON CLI.
wide = spec(1.5,1250,8,3,3)
small = spec(1.5,750,6,3,2)
case = dict(sections=[wide,small,lead],lengths_nm=[232])
result = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.tetra_vector",
                                  "--cascade"],input=json.dumps(case).encode())
mixed = json.loads(result)
assert mixed["channel_counts"] == [2,1]
assert mixed["unitarity_error"] < 1.e-10 and mixed["reciprocity_error"] < 1.e-10
for a,b in [(wide,small),(small,wide),(cut,small),(small,cut)]:
    q = tv.cascade(sections=[a,b],lengths_nm=[])
    np.testing.assert_allclose(q["S"],tv.step(left=a,right=b)["S"],atol=1.e-11)

for wrong in [dict(lengths_nm=[]),dict(lengths_nm=[-1]),dict(incident_sqrt_W=[[1,0]]),
              dict(sections=[small,dict(small,frequency_Hz=1.9e14),small]),
              dict(sections=[small,spec(.8,count=0),small])]:
    with np.testing.assert_raises(ValueError):
        tv.cascade(**dict(case,**wrong))
