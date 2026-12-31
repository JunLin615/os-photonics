"""Open-path Babinet subtraction, non-neighbor returns and signed probe flux."""
from cmath import exp
from math import tau
from os_photonics import aperture_patches
from os_photonics.utilities import guide

case=guide("aperture_return")["example"]
case["plane"]["ey"]=[[[0,0]]]
def grid(z):
    return dict(frame=dict(case["frame"],origin_nm=[0,0,z]),shape=[1,1],dx_nm=200,dy_nm=200)
def patch(z,r=0,t=1):
    return dict(grid(z),r=[r,0],t=[t,0])
def g(z):
    k=tau*z/500
    return 200**2*exp(1j*k)*(1-1j*k)/(tau*z**2)
def run():
    return aperture_patches.solve(**case)
case.update(screens=[patch(1000),patch(2000),patch(3000)],probes=[
    dict(grid(1500),gap=1,detector=dict(shape=[1,1],pitch_nm=[10,10],
         center_nm=[0,0],samples_per_axis=2)),dict(grid(4000),gap=3)])
plain=run()
assert abs(complex(*plain["observations"][1]["E_V_m"]["x"][0][0])-2*g(4000))<1e-13
case["screens"][1]=patch(2000,t=0)
blocked=run()
assert abs(complex(*blocked["observations"][1]["E_V_m"]["x"][0][0])
           -2*(g(4000)-g(2000)**2))<1e-13
case["screens"]=[patch(1000,.4),patch(2000),patch(3000,.6)]
out=run()
assert out["status"]=="converged"
ref=.6*g(2000)*2*g(3000)/(1-.4*.6*g(2000)**2)
assert abs(complex(*out["incident_back"][0]["ex"][0][0])-ref)<1e-13
assert aperture_patches.solve(**dict(case,max_sweeps=1))["status"]=="unresolved"
case["screens"]=[patch(1000),patch(2000)]
case["probes"]=case["probes"][:1]
case["rear"]=dict(plane=case["plane"],frame=dict(case["frame"],origin_nm=[0,0,3000],v=[0,-1,0]))
balanced=run()["observations"][0]
assert abs(complex(*balanced["E_V_m"]["x"][0][0])-4*g(1500))<1e-13
assert abs(balanced["detector"]["active_W"])<1e-30
print(ref,balanced["detector"]["active_W"])

# Whole-space coherent field. A transparent patch must not repeat the drive.
from math import isclose
from os_photonics._radiation import hemisphere, open_power
case.pop("rear")
case.update(radiation=dict(polar=12,azimuth=32))
case["plane"]["active_nm"]=[100,80]
budget=run()["radiation"]
assert isclose(budget["drive_W"],budget["forward_W"],rel_tol=1e-13)
assert budget["reverse_W"]==0
p=case["plane"]
assert isclose(budget["drive_W"],hemisphere(dict(p,dx_nm=100,dy_nm=80),12,32),rel_tol=1e-13)
drive=dict(plane=p,frame=case["frame"])
assert isclose(open_power(drive,[drive],**case["radiation"])["forward_W"],4*budget["drive_W"])
case["screens"]=[patch(1000,.4,0)]
echo=run()
assert isclose(echo["radiation"]["reverse_W"],
               .16*hemisphere(echo["incident_front"][0],12,32),rel_tol=1e-12)
print(echo["radiation"])

# A quadrature-phase unitary screen conserves normal-channel power
# under coherent illumination from both directions.
case["screens"]=[dict(patch(1000,t=.8),r=[0,.6]),patch(2000,.4,0)]
radiated=run()["radiation"]
first,last=radiated["upstream"]
assert first["back_W"]>0 and abs(first["signed_loss_W"])<1e-14*first["front_W"]
assert isclose(radiated["screen_loss_W"],.84*last["front_W"],rel_tol=1e-13)
assert isclose(last["pixel_loss_W"][0][0],last["signed_loss_W"])

# One Fourier bin with sin(theta)=0.6. Equal tangential p and s fields
# see reciprocal and direct cos(theta) weights, respectively.
import numpy as np
from os_photonics._radiation import angular_sheet
a = np.arange(4)*np.pi/2
field = [np.stack([np.cos(a),np.sin(a)],axis=1).tolist()]
zero = [[[0,0]]*4]
empty = dict(ex=zero,ey=zero,wavelength_nm=600,field_unit_v_m=1,dx_nm=250,dy_nm=200)
normal = 4*250*200*1e-18/(2*376.730313)
for key,weight in (("ex",1/.8),("ey",.8)):
    beam = dict(empty,**{key:field})
    loss = angular_sheet(beam,empty,empty,empty,[1,4])
    print(key,loss["signed_loss_W"]/normal)
    assert isclose(loss["signed_loss_W"],normal*weight,rel_tol=1e-13)
case["radiation"]["screen_fft_shapes"]=[[4,4],[4,4]]
oblique = run()["radiation"]
assert oblique["forward_W"]==radiated["forward_W"]
assert abs(oblique["upstream"][0]["signed_loss_W"])<1e-13*first["front_W"]
assert isclose(oblique["screen_loss_W"],.84*oblique["upstream"][1]["front_W"],rel_tol=1e-13)
assert oblique["upstream"][1]["omitted_norm_fraction"]["front"]>0
