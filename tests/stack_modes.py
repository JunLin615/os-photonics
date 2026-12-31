"""Analytic split limit and independent homogeneous boundary determinant."""
from os_photonics import solve
from os_photonics.cubepolar import build,focus_guided,read_focus
from math import pi,exp
import cmath

case=solve({"task":"examples"})["stack_modes"]
modes=solve(case)["result"]["modes"]
assert len(modes)==4
k=2*pi/532
for mode in modes:
    # Independent complex traveling-wave continuation of the decaying top field.
    u=mode["u"]
    f,h=1,-1j*u
    for l in case["layers"]:
        q=cmath.sqrt(l["n"]**2-1-u*u)
        y=q/(1 if mode["polarization"]=="TE" else l["n"]**2)
        p=cmath.exp(1j*q*k*l["thickness_nm"])
        a,b=(f+h/y)*p/2,(f-h/y)/p/2
        f,h=a+b,y*(a-b)
    assert abs(h-1j*u*f)<1e-12
    padded=solve(dict(case,layers=[dict(n=1,thickness_nm=40)]+case["layers"]))["result"]
    other=next(o for o in padded["modes"] if o["polarization"]==mode["polarization"]
               and o["order"]==mode["order"])
    assert abs(other["u"]-u)<1e-13
    assert abs(other["residue"]-mode["residue"]*exp(-80*k*u))<1e-12

pupil=dict(source="synthetic",power_W=.001,na=.8,inner_na=.2,origin_xy_nm=[9,15],radial=16)
def patch(layers):
    support=dict(n=1,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,
                 near_nm=[[7,4,-20]],support_layers=layers,panels=5)
    return dict(task="array_patch",source="synthetic",periods=[2,1],indices=[[[1.4,.04]]],
                pixel_nm=30,support=support,export_models=True)

def beam(layers):
    return solve(dict(patch(layers),operation="finite",wavelength_nm=532))["result"]["finite"]["beam"]

a,b=[beam([dict(n=1.6,n_z=1.62,thickness_nm=300/j)]*j) for j in (1,3)]
for x,y in zip(a["modes"],b["modes"]):
    for name in ("u","residue"):
        assert abs(x[name]-y[name])<1e-12
assert abs(a["guided_W"]-b["guided_W"])<1e-18
r=beam(case["layers"])
print(r["guided_W"],r["balance_error_W"])
assert r["guided_W"]>0 and abs(r["balance_error_W"])<1e-14
packet=build(patch(case["layers"]),wavelengths_nm=[532])
jones=[[1,0],[0,0]]
flux=read_focus(packet,[dict(wavelength_nm=532,weight=1,ensemble=[[1,*jones]])])["rows"][0]
sectors=focus_guided(packet,532,jones,[[0,135],[135,360]],panels=128)["rows"]
assert abs(sum(row["power_W"] for row in sectors)-flux["guided_W"])<1e-17
