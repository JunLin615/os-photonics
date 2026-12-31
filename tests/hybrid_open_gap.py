"""Synthetic spacer, independent grazing residue and reciprocal station reversal."""
import json
import math
import subprocess
import sys

import numpy as np
from os_photonics import hybrid_band, hybrid_fiber, hybrid_facet, hybrid_radiation


def complex_array(pairs):
    a = np.array(pairs)
    return a[...,0]+1j*a[...,1]


def cli(module,case):
    return json.loads(subprocess.check_output(
        [sys.executable,"-BI","-m","os_photonics."+module],input=json.dumps(case).encode()))


fiber = dict(hybrid_fiber.example(),frequencies_Hz=["194e12"])
params = hybrid_fiber.band(**fiber)["parameters"]
params.update(wavelength_nm=299792458e9/194e12)
host = dict(core_nm=[1,1],n_core=1,n_clad=1)
gap = dict(guide=host,length_nm=180,continuous_orders=[32,48])
params["layers"].insert(1,gap)
trial = cli("hybrid_facet",params)["fine"]
S = complex_array(trial["S"])
gram = S.conj().T@S
for g in trial["radiation"].values():
    gram += complex_array(g)
np.testing.assert_allclose(gram,np.eye(12),atol=1e-11)
print("unit fifth wave",trial["drives"][4])
assert trial["drives"][4]["gap1"]["radiation_W"]>0
reverse = hybrid_facet.solve(**dict(params,left=params["right"],right=params["left"],
                                    layers=params["layers"][::-1]))["fine"]
Sr = complex_array(reverse["S"])
np.testing.assert_allclose(S[:6,6:],Sr[:6,6:].T,atol=1e-11)
# Fundamental unit Hx trace with equal Hermite scales s. The integral of
# cos(phi)^2 is pi and the squared Fourier Gaussian is s^2/pi exp(-(ks)^2).
k = math.tau/params["wavelength_nm"]
s = 280
A,B = hybrid_radiation.gap(gap,[s,s],k,2,"both")
expected = math.pi/(2*k*180)*(k*s)**2*math.exp(-(k*s)**2)
np.testing.assert_allclose([A[0,0].real,B[0,0].real],[expected,-expected],rtol=1e-12)
print("analytic residue",expected)
# Independent full-hemisphere integral for a left-hand spacer and substrate.
window = dict(id="all",side="left",theta_rad=[0,math.pi/2],
              phi_rad=[0,math.tau],orders=[48,64])
load = dict(orders=[48,64],gap_n=1,gap_nm=95)
case = dict(fiber,entrance_n=1.4,left_load=load,windows=[window],subspaces=[[],[2,1,1,2]])
row = hybrid_band.solve(**hybrid_fiber.band(**case))["samples"][0]
external = complex_array(row["radiation"]["left"])
angular = complex_array(row["windows"]["all"]["forms"]["total"])
print("hemisphere delta",np.linalg.norm(external-angular))
np.testing.assert_allclose(external,angular,atol=1e-10)
# Recover the direct junction when the spacer shrinks.
base = dict(params,layers=[])
direct = complex_array(hybrid_facet.solve(**base)["fine"]["S"])
thin = complex_array(hybrid_facet.solve(**dict(base,layers=[dict(gap,length_nm=.001)]))["fine"]["S"])
print("thin change",np.linalg.norm(thin-direct))
assert np.linalg.norm(thin-direct)<1e-4
