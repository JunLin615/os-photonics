"""Independent tilted-plane and parallel-plate comparisons."""
import numpy as np

from os_photonics import solve, wedge
from os_photonics.utilities import guide

job = guide("wedge")["example"]
out = wedge.solve(**job)
assert out["status"] == "sampled"
assert out["cases"][2]["slit_T_W"] > .00086 > out["cases"][0]["slit_T_W"]
assert wedge.solve(**dict(job,returns=1))["status"] == "unresolved"
print([case["slit_T_W"] for case in out["cases"]])

# No interfaces. Direct lab E and H on a tilted segment by Gauss integration.
slit = [-11000,40000]
alpha = np.radians(23)
u, w = np.polynomial.legendre.leggauss(96)
s = (slit[1]+slit[0])/2+u*(slit[1]-slit[0])/2
x = s*np.cos(alpha)
z = job["substrate_thickness_nm"]+s*np.sin(alpha)
k = 2*np.pi/532
kx = k*np.sin(np.radians(12))+8*u/30000
kz = np.sqrt(k*k-kx*kx)
dk = 8*w/30000
a = np.exp(-16*u*u)
a *= np.sqrt(.0005/np.sum(a*a*dk))
phase = np.exp(1j*(np.outer(x-8000,kx)+np.outer(z,kz)))
e = phase@(a*dk/np.sqrt(kz/k))
h = phase@(a*dk/np.sqrt(kz/k)*(kz*np.cos(alpha)-kx*np.sin(alpha))/k)
reference = (e*h.conj()).real@w*(slit[1]-slit[0])/(4*np.pi)
for pol in ("s","p"):
    beam = dict(job["beams"][0], polarization=pol,x_nm=8000)
    check = wedge.solve(**dict(job,beams=[beam],wedge_deg=23,substrate_n=1,
                               returns=1,slit_T_nm=slit))
    for case in check["cases"]:
        assert abs(case["slit_T_W"]-reference)<1e-13
        assert abs(case["slit_R_W"])<1e-24

# Parallel limit against all orders summed in the angular walkoff kernel.
coating = dict(layers=[dict(n=[1.8,.03],thickness_nm=73)],
               back_layers=[dict(n=1.32,thickness_nm=90)],exit_n=1.2)
test = dict(job,**coating,samples=128,wedge_deg=0,slit_R_nm=slit,slit_T_nm=slit,returns=10)
rows = wedge.solve(**test)["cases"]
for j,beam in enumerate(job["beams"]):
    stack = dict(coating,substrate_n=1.5,substrate_thickness_nm=60000,
                 **{key:beam[key] for key in ("angle_deg","wavelength_nm","polarization")})
    data = solve([dict(task="walkoff",source="synthetic",stack=dict(stack,coherence=mu),
                       angular_samples=64,waist_nm=30000,slit_nm=slit) for mu in job["coherence"]])
    for row,record in zip(rows,data):
        for key in ("slit_R","slit_T"):
            value = record["result"]["angular"][key]*beam["power_W"]
            assert abs(value-row["by_beam"][j][key+"_W"]) < 1e-14

# Mirror geometry, offsets and both apertures.
def mirror(pair):
    return [-pair[1],-pair[0]]
opposite = dict(job,wedge_deg=-job["wedge_deg"],slit_T_nm=mirror(job["slit_T_nm"]),
                slit_R_nm=mirror(job["slit_R_nm"]),
                beams=[dict(b,angle_deg=-b["angle_deg"]) for b in job["beams"]])
for original,flipped in zip(out["cases"],wedge.solve(**opposite)["cases"]):
    for key in ("slit_T_W","slit_R_W"):
        assert abs(original[key]-flipped[key])<1e-15
for bad in [dict(wedge_deg=40), dict(coherence=[-1]), dict(exit_n=.1), dict(samples=17)]:
    try:
        wedge.solve(**dict(job,**bad))
    except ValueError:
        continue
    raise AssertionError(bad)

# Independent one-return s field. Reflect each glass wavevector about
# the rear normal and match scalar E, without rotated Fourier variables.
alpha = np.radians(.08)
q = kx/k
g = np.sqrt(1.5**2-q*q)
p = kz/k
normal = g*np.cos(alpha)-q*np.sin(alpha)
back_q = q+2*normal*np.sin(alpha)
back_z = 2*normal*np.cos(alpha)-g
air_z = np.sqrt(1-back_q**2)
rear_z = np.sqrt(1-(q*np.cos(alpha)+g*np.sin(alpha))**2)
prompt = (p-g)/(p+g)
returned = 2*p/(p+g)*(normal-rear_z)/(normal+rear_z)*2*back_z/(back_z+air_z)
returned = returned*np.exp(1j*k*60000*(g+back_z))
fields = []
for f, tangent, axial in [(prompt,q,p),(returned,back_q,air_z)]:
    matrix = np.exp(1j*k*np.outer(s,tangent))
    amp = a*dk/np.sqrt(p)*f
    fields.append((matrix@amp,matrix@(amp*axial)))
test = wedge.solve(**dict(job,beams=job["beams"][:1],returns=1,slit_R_nm=slit))
for case in test["cases"]:
    flux = sum((e*h.conj()).real*case["coherence"]**abs(i-j)
               for i,(e,_) in enumerate(fields) for j,(_,h) in enumerate(fields))
    assert abs(flux@w*(slit[1]-slit[0])/(4*np.pi)-case["slit_R_W"]) < 1e-13
