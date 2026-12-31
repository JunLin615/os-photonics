"""Coherent pupil checks in front of a lossy multilayer."""
import numpy as np

from os_photonics.focus_loss import solve
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
pupil = dict(case["glass_pupil"],radial=20,azimuth=24)
cell = dict(pitch_nm=30,cells=[dict(n=[1.5,.03],center_nm=[0,0,30])])
one = dict(amplitude=[1,0])


def run(terms,point=(0,0,-55),**options):
    return solve(**dict(case,near_nm=[point],glass_pupil=dict(pupil,modes=terms)),**options)


def field(out):
    return np.array([complex(*z) for label in ("E","Z0H") for z in out["rows"][0][label]])


# Moving a constant pupil term within the rear face agrees with
# translating the ordinary annulus. A global i rotates every field.
for options in ({},cell):
    offset = [25,-6,0]
    ref = solve(**dict(case,glass_pupil=dict(pupil,origin_xy_nm=offset[:2])),**options)
    out = run([dict(amplitude=[0,2],offset_nm=offset)],case["near_nm"][0],**options)
    assert out["status"]=="computed" and abs(out["pupil_mean_square"]-4)<1e-12
    assert max(abs(field(out)-1j*field(ref)))<1e-10

# A third-order vortex has no on-axis vector component. The single
# centered point sees no drive, even with a reflecting lossy substrate.
vortex = dict(one,order=3,exponent=2)
dark = run([vortex],**cell)
bright = run([dict(vortex,order=0)],**cell)
print(dark["cell_absorbed_W"],bright["cell_absorbed_W"])
assert max(abs(field(dark)))<1e-12
assert dark["cell_absorbed_W"][0]<1e-30 and bright["cell_absorbed_W"][0]>1e-8
# Different orders are orthogonal before the stack. Power-normalized
# fields recombine linearly after the joint dipole solve.
second = dict(one,offset_nm=[0,0,80],amplitude=[0,1])
point = [60,-15,-43]
coarse = run([vortex,second],point,**cell)
assert coarse["status"]=="quadrature_unresolved"
pupil.update(radial=32)
left = run([vortex],point,**cell)
right = run([second],point,**cell)
both = run([vortex,second],point,**cell)
assert both["status"]=="computed"
assert abs(left["pupil_mean_square"]+1-both["pupil_mean_square"])<1e-12
def raw(out):
    return np.sqrt(out["pupil_mean_square"])*field(out)
print(max(abs(raw(left)+raw(right)-raw(both))))
assert max(abs(raw(left)+raw(right)-raw(both)))<1e-11
try:
    run([one,dict(amplitude=[-1,0])])
except ValueError as exc:
    assert "vanishing" in str(exc)
else:
    raise AssertionError("zero illumination accepted")

# Synthesize (cos phi, sin phi) from opposite circular vortices.
# TM has only a longitudinal electric field on the symmetry axis.
h = .5**.5
radial = [dict(order=m,amplitude=[h,0],jones=[[h,0],[0,-m*h]]) for m in (-1,1)]
for options in ({},cell):
    result = run(radial,**options)
    assert result["status"]=="computed"
    assert abs(result["pupil_mean_square"]-1)<1e-12
    f = field(result)
    assert abs(f[2])>.1 and max(abs(np.delete(f,2)))<1e-11
