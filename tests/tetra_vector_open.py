"""Synthetic offset PEC splice and independent continuous TE10 aperture integral."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import tetra_mesh, tetra_vector as tv


def section(x=0, width=750, nx=8, ny=3, decay=5):
    mesh = tetra_mesh.box(axes_nm=[[x+i*width/nx for i in range(nx+1)],
                                   [325*j/ny for j in range(ny+1)],[0,10]],
                          regions=[[["glass"] for j in range(ny)] for i in range(nx)])
    return dict(mesh=mesh,boundary="zmin",frequency_Hz=200.e12,
                n=dict(glass=1.5),count=4,evanescent_count=decay)


def pairs(v):
    return np.array(v)@[1,1j]


left,right = section(),section(180,nx=9)
window = section(180,570,6,decay=3)
cross = tv.cascade(sections=[left,right],lengths_nm=[],apertures=[window])
via = tv.cascade(sections=[left,window,right],lengths_nm=[0])
rev = tv.cascade(sections=[right,left],lengths_nm=[],apertures=[window])
s = pairs(cross["S"])
print("offset splice",s)
assert 0 < abs(s[0,1]) < 1 and abs(cross["seams"][0]["common_nm2"]-570*325)<1.e-7
np.testing.assert_allclose(s,pairs(via["S"]),atol=1.e-10)
np.testing.assert_allclose(s,pairs(rev["S"])[::-1,::-1],atol=1.e-10)
assert max(cross["unitarity_error"],cross["reciprocity_error"]) < 1.e-10
for wrong in [None,[],[left],[section(181,570)],[dict(window,frequency_Hz=1.e14)]]:
    with np.testing.assert_raises(ValueError):
        tv.cascade(sections=[left,right],lengths_nm=[],apertures=wrong)

line = tv.cascade(sections=[left]*3,lengths_nm=[200],apertures=[left,left])
beta = np.sqrt((1.5*2*np.pi*200.e12/299792458*1.e-9)**2-(np.pi/750)**2)
assert abs(pairs(line["S"])[1,0]-np.exp(200j*beta)) < .005


def reference():
    # Normalized Ey = sqrt(2/ab) cos(pi x/a), centered box. Independent
    # midpoint sum in azimuth and |kz|/k, without meshing the aperture.
    a,b = 750.e-9,325.e-9
    k = 2*np.pi*200.e12/299792458
    neff = np.sqrt(1.5**2-(np.pi/(a*k))**2)
    phi = (np.arange(512)+.5)*(2*np.pi/512)
    c,d = np.cos(phi),np.sin(phi)
    y = 0.
    for limit in (1.,4.):
        u = (np.arange(1024)[:,None]+.5)*limit/1024
        z = u if limit == 1 else 1j*u
        rho = np.sqrt((1-z**2).real)
        x = rho*c*k*a/(2*np.pi)
        ft2 = 2*a*b*((np.sinc(x-.5)+np.sinc(x+.5))/2*np.sinc(rho*d*k*b/(2*np.pi)))**2
        y += limit*k*k/(2*np.pi*neff)*np.mean(ft2*u*(c*c*z+d*d/z))
    return (1-y)/(1+y)


expected = reference()
for grid in [(6,2),(12,5)]:
    case = dict(section=section(nx=grid[0],ny=grid[1],decay=0),exterior_n=1.,
                incident_sqrt_W=[[1,0]])
    result = tv.radiate(**case)
    r = pairs(result["S"])[0,0]
    print("aperture", grid,r,expected,result["radiated_W"],result["truncation"])
    assert abs(result["balance_W"]) < 1.e-11
    assert abs(result["exterior_evanescent_imag_W"]-2*r.imag) < 1.e-10
assert abs(r-expected) < .01
assert abs(result["radiated_W"]-(1-abs(expected)**2)) < .01

q = dict(section=section(width=1250),exterior_n=1.2,incident_sqrt_W=[[1,.2],[.1,-.4]])
raw = subprocess.check_output([sys.executable,"-BI","-m","os_photonics.tetra_vector",
                               "--radiate"],input=json.dumps(q).encode())
result = json.loads(raw)
assert abs(result["balance_W"]) < 1.e-10 and result["reciprocity_error"] < 1.e-10
assert len(result["evanescent_sqrt_W"]) == 5
assert abs(result["guide_evanescent_imag_W"]) > 1.e-5
assert result["truncation"]["omitted_power_W"] is None
assert 0 < result["radiated_W"] < 1.21
assert abs(2*np.vdot(pairs(q["incident_sqrt_W"]),pairs(result["reflected_sqrt_W"])).imag+
           result["guide_evanescent_imag_W"]-result["exterior_evanescent_imag_W"]) < 1.e-10
for wrong in [dict(exterior_n=-1),dict(azimuth_count=7),dict(evanescent_limit=-1)]:
    with np.testing.assert_raises(ValueError):
        tv.radiate(**dict(q,**wrong))

short = dict(rectangle=dict(width_nm=1250,height_nm=325,cells_xy=[8,3],origin_nm=[100,30]),
             n=1.5,frequency_Hz=200.e12,count=4,evanescent_count=5)
moved = tv.radiate(**dict(q,section=short))
# Real modes can flip sign when equal edge maxima round differently.
def traces(spec):
    return pairs(tv.modes(**spec)["E_V_m"]).reshape(-1,2)
phase = np.sign((traces(short).conj()*traces(q["section"])).sum(axis=0).real)
np.testing.assert_allclose(pairs(moved["S"])*np.outer(phase,phase),pairs(result["S"]),
                           rtol=0,atol=1.e-10)
assert moved["truncation"]["omitted_evanescent"] > 0
