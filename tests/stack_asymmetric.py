from os_photonics import solve

def modes(d):
    return solve(dict(task="stack_modes",wavelength_nm=1000,rear_n=1.45,
                      layers=[dict(n=2,thickness_nm=d/2)]*2))["result"]["modes"]

assert modes(70)==[]
assert len(modes(100))==1
for pol in ["TE","TM"]:
    analytic = solve(dict(task="aslab",wavelength_nm=1000,n_core=2,n_bottom=1.45,n_top=1,
                          thickness_nm=500,polarization=pol))["result"]["modes"]
    got = [o for o in modes(500) if o["polarization"]==pol][::-1]
    assert len(analytic)==len(got)
    for a,b in zip(analytic,got):
        assert abs(a["n_eff"]-b["effective_n"])<1e-12

case=solve({"task":"examples"})["stack_modes"]
layers=case["layers"]
pupil=dict(source="synthetic",power_W=.001,na=1.25,inner_na=.8,origin_xy_nm=[9,15],radial=16)
def beam(panels):
    support=dict(n=1.35,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,
                 near_nm=[[7,4,-20],[7,4,-390]],support_layers=layers,panels=panels)
    return solve(dict(task="array_patch",source="synthetic",periods=[2,1],indices=[[[1.4,.04]]],
                pixel_nm=30,support=support,export_models=True,operation="finite",
                wavelength_nm=532))["result"]["finite"]

low=beam(8)
assert low["status"]=="illumination_unresolved" and low["near"]["status"]=="source_unresolved"
pupil["radial"]=24
a,b=beam(7),beam(8)
for r in (a,b):
    f=r["beam"]
    print(len(f["modes"]),f["guided_W"],f["balance_error_W"],r["near"]["status"])
    assert f["guided_W"]>0 and abs(f["balance_error_W"])<1e-14
    assert r["near"]["status"]=="computed"
assert abs(a["beam"]["guided_W"]-b["beam"]["guided_W"])<1e-15
