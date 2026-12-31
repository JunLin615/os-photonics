"""Slab count and automatic residue windows versus independent dispersion roots."""
from math import pi,sqrt,tan
from os_photonics.sheet_edges import slab_modes,solve
from os_photonics.utilities import guide
import numpy as np

job = dict(guide("sheet_edges")["example"],media_n=[1,1.5,1],contour_depth=.125,
           radial_nodes=192,evanescent_limit=2)
r = solve(**job,guided_splits=dict(max_modes=2))
manual = solve(**job,guided_splits=[1.18])
print(r["slab_modes"])
for p in r["slab_modes"]:
    x = sum(p["neff"])/2
    h = sqrt(2.25-x*x)
    assert abs(h*tan(h*pi/4)-sqrt(x*x-1)*(2.25 if p["polarization"]=="TM" else 1))<1e-13
for ch,ref in zip(r["guided_channels"],manual["guided_channels"]):
    assert ch["orders"]==([0] if ref["power_W"]>1e-20 else [])
    np.testing.assert_allclose(ch["power_W"],ref["power_W"],rtol=1e-8,atol=1e-28)
args = dict(media_n=[1,2,1.4],thickness_nm=900,wavelength_nm=600,max_modes=20)
modes = slab_modes(**args)
for p in modes:
    x = sum(p["neff"])/2
    h = sqrt(4-x*x)
    g,d = [sqrt(x*x-n*n)*((2/n)**2 if p["polarization"]=="TM" else 1) for n in (1,1.4)]
    assert abs((h*h-g*d)*np.sin(3*pi*h)-h*(g+d)*np.cos(3*pi*h))<1e-12
print(len(modes))
assert len(modes)==9
with np.testing.assert_raises(ValueError):
    slab_modes(**dict(args,max_modes=8))
