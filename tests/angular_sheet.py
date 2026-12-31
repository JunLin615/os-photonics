"""Synthetic angular harmonics and tilted multiple returns."""
import numpy as np
from os_photonics._angular_sheet import prepare
from os_photonics.aperture_return import solve
from os_photonics.utilities import guide

case = guide("aperture_return")["example"]
screen = case["screens"][0]
del screen["r"], screen["t"]
film = dict(source="synthetic", layers=[dict(n=2,thickness_nm=100)],fft_shape=[8,8])
screen["angular_coating"] = film
out = solve(**case)
assert out["status"] == "converged"
assert out["films"][0]["omitted_bins"]>0
assert set(out["films"][0]["last_omitted_norm_fraction"]) == {"t_front","r_back","r_front","t_back"}
print(len(out["residual_V_m"]),out["films"][0])
# Matched film, no omitted bins on this deliberately coarse numerical grid.
film["layers"][0]["n"] = 1
screen.update(dx_nm=400,dy_nm=400)
matched = solve(**case)
assert matched["films"][0]["omitted_bins"]==0
bare = solve(**dict(case,screens=[dict({k:v for k,v in screen.items() if k!="angular_coating"},
                                      r=[0,0],t=[1,0]),case["screens"][1]]))
for side in ("reflected","transmitted"):
    for key in ("ex","ey"):
        np.testing.assert_allclose(matched[side]["plane"][key],bare[side]["plane"][key],atol=1e-14)

# Oblique diagonal s and p harmonics. Compare single-slab Airy amplitudes.
film["layers"][0]["n"] = 2
screen.update(shape=[8,8],dx_nm=125,dy_nm=125)
blocks,_ = prepare(screen,case["plane"])
j,i = np.indices((8,8))
phase = np.exp(2j*np.pi*(i+j)/8)
def pairs(z):
    return np.stack((z.real,z.imag),axis=-1).tolist()

q0,q1 = .5**.5,3.5**.5
for sign,y0,y1 in ((1,1/q0,4/q1),(-1,q0,q1)):
    r = (y0-y1)/(y0+y1)
    f = np.exp(2j*np.pi*q1/5)
    shift = np.exp(-2j*np.pi*q0/5)
    R = r*(1-f*f)/(1-r*r*f*f)
    T = (1-r*r)*f/(1-r*r*f*f)
    for op,factor in zip(blocks,(T,R,R,T)):
        result = op(dict(ex=pairs(phase),ey=pairs(sign*phase)))
        np.testing.assert_allclose(result["ex"],pairs(factor*phase*shift),atol=1e-13)
        np.testing.assert_allclose(result["ey"],pairs(sign*factor*phase*shift),atol=1e-13)
