"""Coherent sum versus separate native LC plane-wave solutions."""
import numpy as np
import os_optics_lc as lc
from os_photonics import lc_exchange,solve

material = lc.Material(n_o=lc.Cauchy(1.48,.004),n_e=lc.Cauchy(1.60,.012),
                       k11_pn=14.,k33_pn=16.,eps_par=3.5,eps_perp=7.5)
cell = lc.Cell(material,gap_um=3.,mode="VA",pretilt_deg=88.,alignment_azimuth_deg=30.,
               incident_index=1.)
drive = lc.DriveMap.linear(4,0.,6.)
pattern = [[0,3],[3,0]]
field = np.array([[[1,.5j],[1,0]],[[1j,-1],[-.2,.3]]])
args = dict(cell=cell,drive=drive,source="synthetic",wavelength_nm=532,pattern=pattern,
            incident_xy=field,dx_nm=1000.,dy_nm=1200.,carrier_uv=[.1,.05],max_omitted_fraction=0)
out = lc_exchange.beam_spectrum(**args)
assert len(out["bins"])==4
job = out["request"]
expected = np.zeros_like(field)
for j,i in np.ndindex(2,2):
    u,v = .1-i*532/2000,.05-j*532/2400
    signs = np.array([[1,(-1)**i],[(-1)**j,(-1)**(i+j)]])[...,None]
    a = (field*signs).mean(axis=(0,1))
    inc = lc.Incident(jones=tuple(a),polar_deg=np.degrees(np.arcsin(np.hypot(u,v))),
                      azimuth_deg=np.degrees(np.arctan2(v,u)))
    native = lc.pattern_field(cell,drive,pattern,inc,532.,method="berreman")
    expected -= native.field*signs
actual = np.stack([np.array(job[key]) @ [1.,1j] for key in ("ex","ey")],axis=2)
print(np.max(abs(expected-actual)),job["carrier_uv"])
np.testing.assert_allclose(expected,actual,rtol=0,atol=1e-12)
assert solve(dict(job,z_nm=2500))["result"]["ez"]
assert lc_exchange.beam_spectrum(**dict(args,dx_nm=100))["status"]=="unresolved"
