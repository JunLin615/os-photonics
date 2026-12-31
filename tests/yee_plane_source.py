"""Recover both incident Jones vectors from finite sheet samples."""
import numpy as np
from os_photonics.yee3d import C, MU, solve, sheet_drives

geometry = dict(shape=[6,7,8],pitch_nm=40,courant=.5,steps=60)
lines = [dict(wavelength_nm=w,azimuth_deg=a,angle_deg=b,
              forward_V_m=[[1,.3],[.1,-.5]],backward_V_m=[[0,-.4],[.3,.8]])
         for w,a,b in [(600.,30.,20.),(400.,-45.,40.)]]
for axis in "xyz":
    drives = sheet_drives(**geometry,axis=axis,indices=[2,4],lines=lines)
    n = "xyz".index(axis)
    for line in lines:
        k = 2*np.pi/(line["wavelength_nm"]*1e-9)
        theta,phi = np.radians([line["angle_deg"],line["azimuth_deg"]])
        t = np.array([np.cos(phi),np.sin(phi)])
        clock = np.exp(1j*k*20e-9*(np.arange(60)+.5))
        current = np.zeros((2,2),complex)
        for d in drives:
            j = "xyz".index(d["axis"])
            xy = np.array([d["ijk"][i%3]+.5*(i%3==j) for i in (n+1,n+2)])*40e-9
            a = clock@d["J_A_m2"]/30*np.exp(-1j*k*np.sin(theta)*(t@xy))*40e-9
            key = (d["ijk"][n]//2-1,(j-n-1)%3)
            if current[key]:
                np.testing.assert_allclose(a,current[key],rtol=1e-12)
            current[key] = a
        p = np.exp(1j*k*80e-9*np.cos(theta))
        for label,K in zip(("forward_V_m","backward_V_m"),[current[0]*p+current[1],current[0]+current[1]*p]):
            Et = -K@t*MU*C*np.cos(theta)/2
            Es = -(K[1]*t[0]-K[0]*t[1])*MU*C/(2*np.cos(theta))
            np.testing.assert_allclose([Es,Et],[complex(*z) for z in line[label]],rtol=1e-12)

with np.testing.assert_raises(ValueError):
    sheet_drives(**geometry,axis="z",indices=[2,4],lines=[dict(lines[0],angle_deg=0,wavelength_nm=160)])
window = np.hanning(60).tolist()
drives = sheet_drives(**geometry,axis="z",indices=[2,4],lines=lines,window=window)
out = solve(**geometry,source="synthetic sheets",drives=drives,cells=[],probes=[],
            absorber=dict(method="pml",layers=4,strength=10),
            plane_readout=dict(planes=[dict(axis="z",index=i) for i in (0,6)],
                               wavelengths_nm=[600.,400.]))
assert abs(out["balance_J"])<1e-12*out["work_J"]
flux = [p["flux_J"] for p in out["plane_spectrum"]["gates"][0]["planes"]]
assert flux[0]<0<flux[1]
print(flux)
