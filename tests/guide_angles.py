"""Independent Gaussian transform, angular partitions and decay bookkeeping."""
import math
import numpy as np
from scipy.integrate import quad
from os_photonics import hybrid_facet as facet, hybrid_band, port_receiver
from os_photonics.utilities import guide

spec = dict(id="full",side="right",theta_rad=[0,math.pi/2],phi_rad=[0,math.tau],orders=[32,96])
c,k,s = 1.4,.01,160
side = dict(n_clad=c,n_core=c)
# Hx fundamental Gaussian, radial and azimuthal projections average to 1/2.
a = np.zeros((32,1))
a[0] = 1
forms = facet._angular(side,[s,s],k,4,"Ey",a,spec)
for name,j in (("s",0),("p",2)):
    exact = quad(lambda u:k*k*c*s*s*math.exp(-(k*c*s)**2*(1-u*u))*u**j,0,1)[0]
    np.testing.assert_allclose(forms[name][0,0],exact,atol=1e-13,rtol=0)

p = guide("hybrid_facet")["example"]
p["right"] = dict(p["right"],n_core=p["right"]["n_clad"])
window = dict(id="near",side="right",width_nm=[350,200],center_nm=[60,30],angle_rad=.4,distance_nm=0)
windows = [spec,dict(spec,id="quarter",phi_rad=[0,math.pi/2]),window,dict(window,id="far",distance_nm=5000)]
report = facet.solve(**p,windows=windows)
trial = report["fine"]
a = [[1,0]]+[[0,.2]]*(len(trial["ports"])-1)
drive = facet.drive(trial,a)
r = drive["windows_W"]
print(report["status"],r,drive["radiation_W"])
for name,v in r["full"].items():
    np.testing.assert_allclose(4*r["quarter"][name],v,atol=1e-10,rtol=0)
assert abs(r["near"]["continuum_decay_cross"])>1e-6
assert abs(r["far"]["continuum_decay_cross"])<abs(r["near"]["continuum_decay_cross"])
for key in ("near","far"):
    row = r[key]
    assert abs(row["continuum"]+row["evanescent"]+row["continuum_decay_cross"]-row["residual"])<1e-13
wave = p.pop("wavelength_nm")
band = hybrid_band.solve(parameters=p,frequencies_Hz=[str(299792458000000000/wave)],
                           source="synthetic",min_overlap=.9,windows=windows)
assert band["status"]=="solved"
sample = band["samples"][0]
result = port_receiver.solve(report=band,channels=sample["channels"],reference_planes_nm=sample["reference_planes_nm"],
    phase="exp(-iwt)",power_unit="W",source="synthetic",lines=[dict(frequency_Hz=sample["frequency_Hz"],incident=a)])
np.testing.assert_allclose(result["windows_W"]["full"]["total"],r["full"]["total"])
