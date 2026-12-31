from os_photonics import solve
pupil=dict(source="synthetic",power_W=.001,na=.8,inner_na=.2,origin_xy_nm=[9,15],radial=16)
support=dict(n=1,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,near_nm=[[7,4,0],[7,4,-1e-7],[7,4,-300+1e-7],[7,4,-300]],support_layers=[dict(n=1.6,thickness_nm=300)],panels=5)
case=dict(task="array_patch",source="synthetic",periods=[2,1],indices=[[[1.4,.04]]],pixel_nm=30,support=support,export_models=True)
r=solve(dict(case,operation="finite",wavelength_nm=532))["result"]["finite"]
from math import pi, tan, sqrt
from os_photonics.cubepolar import build, read_focus

beam = r["beam"]
assert r["status"] == beam["status"] == r["near"]["status"] == "computed"
assert len(beam["modes"]) == 4
for mode in beam["modes"]:
    ne = mode["effective_n"]
    h = sqrt(1.6**2-ne**2)
    t = tan(pi*300*h/532)
    f = 1 if mode["polarization"]=="TE" else 1.6**2
    assert abs(h*(t if mode["order"]==0 else -1/t)-f*sqrt(ne**2-1)) < 1e-12
    assert mode["power_W"] > 0
assert abs(sum(m["power_W"] for m in beam["modes"])-beam["guided_W"]) < 1e-20
assert abs(.001-sum(beam[k+"_W"] for k in ("guided","transmitted","reflected","absorbed"))) < 1e-14
for i in (0,3):
    a,b = r["near"]["rows"][i],r["near"]["rows"][1 if i==0 else 2]
    for j,(u,v) in enumerate(zip(a["total"],b["total"])):
        assert abs(complex(*u)-complex(*v)*(1.6**2 if j==2 else 1)) < 1e-8
packet=build(case,wavelengths_nm=[532])
flux=read_focus(packet,[dict(wavelength_nm=532,weight=1,ensemble=[[1,[1,0],[0,0]]])])["flux"]
assert abs(flux["covered_contribution"]["guided_W"]-beam["guided_W"])<1e-18
print(beam["guided_W"],beam["balance_error_W"])

# Load the same plate with transverse and axial photoelastic response.
from os_photonics.cubepolar import focus_guided
field=dict(source="synthetic",layers=[dict(strain_xy=.001,strain_z=.003,p11=.12,p12=.28,dn=.003)])
hot=build(dict(case,support_field=field),wavelengths_nm=[532])
jones=[[.6,0],[0,.8]]
line=hot["rows"][0]
layer,=line["support_layers"]
assert layer["n"]!=layer["n_z"]
sectors=focus_guided(hot,532,jones,[[0,120],[120,360],[-180,180]],panels=256)["rows"]
for m in sectors[-1]["modes"]:
    n=layer["n"]
    ne=m["effective_n"]
    b=layer["n_z"] if m["polarization"]=="TM" else n
    h=sqrt(b*b-ne*ne)*n/b
    t=tan(pi*layer["thickness_nm"]*h/532)
    f=1 if m["polarization"]=="TE" else n*n
    assert abs(h*(t if m["order"]==0 else -1/t)-f*sqrt(ne*ne-1))<1e-12
guided=read_focus(hot,[dict(wavelength_nm=532,weight=1,ensemble=[[1,*jones]])])["rows"][0]["guided_W"]
assert abs(sectors[-1]["power_W"]-guided)<1e-18
assert abs(sectors[0]["power_W"]+sectors[1]["power_W"]-guided)<1e-18
print(guided,[s["power_W"] for s in sectors])
