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
