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
from os_photonics import finite_aperture
import json

detector = dict(center_nm=[500,600],shape=[1,2],pitch_nm=[180,200],
                active_nm=[140,150],samples_per_axis=2)
job = dict(args,windows_yx=[[2,2],[2,3]],field_unit_v_m=1000,origin_nm=[0,0],
           gap_nm=5000,active_nm=[800,900],subcells=3,detector=detector,tolerance_W=1e-8)
out = json.loads(json.dumps(lc_exchange.finite_beam(**job)))
assert out["status"]=="within_tolerance"
print(out["window_change_W"])
# Build a separate subpixel source grid with explicit native plane-wave solves.
x,y = np.meshgrid(np.arange(2)*1000,np.arange(2)*1200)
for window in out["windows"]:
    ny,nx = window["window_yx"]
    raw = np.zeros((2,3,2,3,2),complex)
    for j,i in np.ndindex(ny,nx):
        fx,fy = (i if i*2<nx else i-nx)/nx,(j if j*2<ny else j-ny)/ny
        u,v = .1+fx*532/1000,.05+fy*532/1200
        a = (field*np.exp(-2j*np.pi*(x*fx/1000+y*fy/1200))[...,None]).sum(axis=(0,1))/(nx*ny)
        inc = lc.Incident(jones=tuple(a),polar_deg=np.degrees(np.arcsin(np.hypot(u,v))),
                          azimuth_deg=np.degrees(np.arctan2(v,u)))
        native = lc.pattern_field(cell,drive,pattern,inc,532.,method="berreman")
        for b,c in np.ndindex(3,3):
            phase = np.exp(2j*np.pi*((x+(c-1)*800/3)*u+(y+(b-1)*300)*v)/532)
            raw[:,b,:,c] -= native.field*phase[...,None]
    # Direct free-space Green sum with actual subpixel positions.
    emitters = [(x[j,i]+(c-1)*800/3,y[j,i]+(b-1)*300,*(1000*80000*raw[j,b,i,c]))
                for j,b,i,c in np.ndindex(2,3,2,3)]
    def sample(a,b):
        return finite_aperture._vector(emitters,a,b,5000,2*np.pi/532,1)
    reference = finite_aperture._detector(detector,sample)
    print(reference["pixel_W"])
    np.testing.assert_allclose(window["detector"]["pixel_W"],reference["pixel_W"],atol=0,rtol=1e-11)
assert np.max(np.abs(out["window_change_W"]))>0
assert lc_exchange.finite_beam(**dict(job,tolerance_W=0))["status"]=="unresolved"
