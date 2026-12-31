"""Synthetic periodic 3D director to finite aperture Fourier coefficients."""
import json
import numpy as np
import os_optics_lc as lc
from os_photonics import lc_exchange, solve

material = lc.Material(n_o=lc.Cauchy(1.48,.004),n_e=lc.Cauchy(1.60,.012),
                       k11_pn=14.,k33_pn=16.,eps_par=3.5,eps_perp=7.5)
cell = lc.Cell(material,gap_um=3.,mode="VA",pretilt_deg=88.,incident_index=1.)
drive = lc.DriveMap.linear(4,0.,5.)
native = lc.subpixel_field(cell,drive,[[0,2],[3,1]],532.,pitch_mm=(.004,.004),
    fill_factor=.9,oversampling=(2,2),fringing_um=0,n_z=8,
    director_3d=lc.Director3D(k22_pn=7.,nodes_per_pixel=3,n_z=8,electrode_gap_um=0.))
assert native.director_3d.converged
jones = [1,.25j]
field = -native.reflected(jones)
last = 1
for n in (9,33):
    record = lc_exchange.subpixel(native,source="synthetic 3D",incident_xy=jones,
                                  shape=[n,n],z_nm=10000)
    job = json.loads(json.dumps(record["request"]))
    result = solve(job)["result"]
    assert 0<record["omitted_fraction"]<last
    last = record["omitted_fraction"]
    # Direct rectangle averaging by midpoint samples along each axis.
    s = ((np.arange(4096)+.5)/4096-.5)*.002*np.sqrt(.9)
    for mx,my in [(0,0),(-1,2),(2,-1)]:
        def phase(m,x):
            return np.exp(-2j*np.pi*m*(x[:,None]+s)/.008).mean(axis=1)
        xy = np.outer(phase(my,native.y_mm),phase(mx,native.x_mm))
        kz = np.sqrt(1-(532/8000)**2*(mx**2+my**2))
        factor = np.exp(2j*np.pi*10000*kz/532)
        for i,key in enumerate(("ex","ey")):
            spectrum = np.fft.fft2(np.asarray(result[key]) @ [1.,1j],norm="forward")
            expected = .9*np.mean(field[...,i]*xy)*factor
            assert abs(spectrum[my,mx]-expected)<1e-8
    print(n,last,result["diagnostics"]["normalized_forward_flux"])
