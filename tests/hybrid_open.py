"""Synthetic elliptical junction, circular dispersion and continuous radiation."""
import cmath
import json
import math
import subprocess
import sys

import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
from scipy.special import jv,jvp,kv,kvp
from os_photonics import hybrid_bend,hybrid_band,hybrid_facet,hybrid_radiation,solve

# Straight circular limit. Independently bracket the order-two hybrid root.
wave = 1550
guide = dict(n_core=1.8,n_clad=1,core_nm=[1100,1100],ellipse=True)
geometry = dict(guide=guide,length_nm=1100,offset_nm=[0,0],slices=1,terms=5,scale_nm=[280,280])
case = hybrid_bend.sections(**geometry)
result = hybrid_facet.solve(**case,wavelength_nm=wave)
assert result["status"]=="computed"
trial = result["fine"]
assert len(trial["ports"])==12
indices = np.array([p["n_eff"] for p in trial["ports"][:6]])
phases = np.exp(2j*math.pi*indices*geometry["length_nm"]/wave)
s = np.array(trial["S"])
np.testing.assert_allclose(s[6:,:6,0]+1j*s[6:,:6,1],np.diag(phases),atol=1e-10,rtol=0)
p = dict(wavelength_nm=wave,n_core=1.8,n_clad=1,radius_nm=550)
he = solve(dict(task="fiberhe",**p))["result"]["n_eff"]
te,tm = [m["n_eff"] for m in solve(dict(task="fiberhigher",**p))["result"]["modes"]]

def dispersion(b):
    a = math.tau*550/wave
    u,w = a*math.sqrt(1.8**2-b*b),a*math.sqrt(b*b-1)
    x,y = jvp(2,u)/(u*jv(2,u)),kvp(2,w)/(w*kv(2,w))
    return (x+y)*(1.8**2*x+y)-(2*b*(1/u**2+1/w**2))**2

higher = brentq(dispersion,1.0001,1.5)
error = indices-[he,he,te,tm,higher,higher]
print("n_eff",indices,"radial differences",error)
assert max(abs(error))<.03

# Bend and a rotated oval joint, frequency and transverse basis changes.
case = hybrid_bend.sections(**dict(geometry,offset_nm=[80,40],slices=2))
case["layers"][0]["guide"].update(core_nm=[1150,1020],angle_rad=.43)
request = dict(source="synthetic",parameters=case,frequencies_Hz=["193e12","194e12"],
               subspaces=[[2,1,1,2]]*2,min_overlap=.9)
report = hybrid_band.solve(**request)
assert report["status"]=="solved"
for row in report["samples"]:
    np.testing.assert_allclose(np.linalg.eigvalsh(row["n_eff_matrix"]),
                               sorted(t["n_eff"] for t in row["native_ports"]),atol=1e-12,rtol=0)
    print("cosines",min(row["min_cosines"]),[(min(v["min_cosines"]),v["spectral_norm_S_change"])
                                             for v in row["refinement"].values()])
    matrix = np.array(row["S"])
    z = matrix[:,:,0]+1j*matrix[:,:,1]
    assert np.linalg.norm(z-z.T)<1e-10
    assert abs(z[6:10,4:6]).max()>.01
    total = z.conj().T @ z
    for block in row["radiation"].values():
        a = np.array(block)
        total += a[:,:,0]+1j*a[:,:,1]
    np.testing.assert_allclose(total,np.eye(12),atol=1e-10,rtol=0)
fail = hybrid_band.solve(**dict(request,min_overlap=.9999,frequencies_Hz=["194e12"]))
assert fail["samples"][0]["status"]=="unresolved_refinement"

# Independent Gaussian impedance by direct sine/cosine transfer through an air gap.
scale,k,c,d = 280,math.tau/wave,1.5,110
def integrand(r):
    u,v = cmath.sqrt(1-r*r),cmath.sqrt(c*c-r*r)
    co,si = cmath.cos(u*k*d),1j*cmath.sin(u*k*d)
    def transfer(a,b):
        return (co*b-si*a)/(co-si*b/a)
    return (scale*k)**2*r*math.exp(-(scale*k*r)**2)*(transfer(1/u,1/v)+transfer(u,v/c**2))

exact = quad_vec(integrand,0,10,points=[1,c],epsabs=1e-10)[0]
right = dict(n_core=c,n_clad=c,core_nm=[1,1])
spec = dict(orders=[40,64],gap_nm=d,gap_n=1)
z = hybrid_radiation.load(right,[scale,scale],k,3,"Ey",spec)[0]
np.testing.assert_allclose(z[0,0],exact,atol=1e-8,rtol=0)
case.update(right=right,wavelength_nm=wave)
window = dict(id="out",side="right",theta_rad=[0,math.pi/2],phi_rad=[0,math.tau],orders=[40,80])
air = hybrid_facet.solve(**case,radiation_load=dict(orders=spec["orders"]),windows=[window])["fine"]
np.testing.assert_allclose(air["radiation"]["right"],air["windows"]["out"]["forms"]["total"],
                           atol=1e-10,rtol=0)
gap = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.hybrid_facet"],
                 input=json.dumps(dict(case,radiation_load=spec,windows=[window])).encode()))["fine"]
assert gap["reciprocity_error"]<1e-10
assert max(abs(a["balance_W"]) for a in gap["drives"])<1e-10
a,b = (t["drives"][4]["right"]["radiation_W"] for t in (air,gap))
print("right power W",a,b,"Gaussian impedance",exact)
assert a-b>.01
np.testing.assert_allclose(gap["radiation"]["right"],gap["windows"]["out"]["forms"]["total"],
                           atol=1e-9,rtol=0)
