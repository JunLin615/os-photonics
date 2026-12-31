"""Synthetic side aperture, independently sampled from volume E and curl."""
from itertools import combinations
import json
import subprocess
import sys
import numpy as np
from os_photonics import tetra_mesh, tetra_vector as tv


def case(nx,ny,nz):
    mesh = tetra_mesh.box(axes_nm=[np.linspace(0,L,n+1).tolist() for L,n in
                                  zip([750,325,450],[nx,ny,nz])],
                          regions=[[["g"]*nz for j in range(ny)] for i in range(nx)])
    return dict(mesh=mesh,n={"g":1.5},frequency_Hz=200e12,count=3,evanescent_count=3,
                incident_sqrt_W=[[1,0],[0,0]])


def independent(mesh,r):
    # Whitney E is constant plus a rigid rotation. Recover at the edge
    # midpoints from H, without the solver's wall coordinates or Duffy grid.
    xyz = np.array(mesh["vertices_nm"])*1e-9
    cells = np.array(mesh["tetrahedra"])
    owners = {tuple(sorted(face)):i for i,t in enumerate(cells) for face in combinations(t,3)}
    faces = mesh["boundaries"]["xmax"]
    ids = [owners[tuple(sorted(f))] for f in faces]
    triangles = xyz[faces]
    x = (triangles+np.roll(triangles,1,axis=1))/2
    offset = x-xyz[cells[ids]].mean(axis=1,keepdims=True)
    e,h = [(np.array(r[key])@[1,1j])[ids,None,:] for key in ("center_E_V_m","center_H_A_m")]
    omega = 2*np.pi*200e12
    mu = 4*np.pi*1e-7
    field = e+.5j*mu*omega*np.cross(h,offset)
    area = abs(np.linalg.det((triangles[:,1:]-triangles[:,:1])[:,:,1:]))/2
    samples = (field[:,:,1:]*area[:,None,None]/3).reshape(-1,2)
    k = omega/299792458
    phi = (np.arange(48)+.5)*np.pi/24
    directions = np.stack([np.cos(phi),np.sin(phi)],1)
    power = []
    for u in (np.arange(64)+.5)/64:
        q = k*np.sqrt(1-u*u)*directions
        ft = np.exp(-1j*q@x[:,:,1:].reshape(-1,2).T)@samples
        tm = (directions*ft).sum(axis=1)
        te = (directions[:,0]*ft[:,1]-directions[:,1]*ft[:,0])
        power.append(np.mean(u*u*abs(te)**2+abs(tm)**2))
    return k*k*np.mean(power)/(4*np.pi*mu*299792458)


load = dict(opening="xmax",radiation={"exterior_n":1})
q = case(6,3,4)
line = tv.sidewall(**q)
beta = np.sqrt((1.5*2*np.pi*200e12/299792458*1e-9)**2-(np.pi/750)**2)
s = np.asarray(line["S"])@[1,1j]
assert abs(s[0,0]) < .02 and abs(abs(s[1,0].real)-abs(np.cos(450*beta))) < .02
for dims in [(6,3,4),(10,4,6)]:
    request = dict(case(*dims),**load)
    raw = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.tetra_vector",
                                   "--sidewall"],input=json.dumps(request).encode())
    r = json.loads(raw)
    check = independent(request["mesh"],r)
    print(dims,"side opening",r["radiated_W"],check,r["balance_W"])
    assert abs(r["radiated_W"]-check) < .001
    assert r["radiated_W"] > .01 and abs(r["balance_W"]) < 1.e-10
    assert max(r["unitarity_error"],r["reciprocity_error"],r["match_error"]) < 1.e-10
other = tv.sidewall(**dict(q,incident_sqrt_W=[[1,.1],[.5,.2]]),
                     opening="ymax",radiation={"exterior_n":1.1})
assert other["radiated_W"] > 0 and abs(other["balance_W"]) < 1.e-10
for group in ("zmax","xmin","absent"):
    with np.testing.assert_raises(ValueError):
        tv.sidewall(**q,opening=group,radiation={"exterior_n":1})
