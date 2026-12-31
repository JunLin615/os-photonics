from os_photonics import solve
pupil=dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15],radial=16)
support=dict(n=1.5,gap_nm=15,feedback_rtol=1e-11,glass_pupil=pupil,near_nm=[[7,4,0],[7,4,-160]],support_layers=[dict(n=1.25,thickness_nm=110),dict(n=1.45,thickness_nm=40)],panels=5)
case=dict(task="array_patch",source="synthetic",periods=[1,1],indices=[[[1.4,.04]]],pixel_nm=30,support=support,export_models=True)

def run(**changes):
    return solve(dict(case,operation="finite",wavelength_nm=532,support=dict(support,**changes)))["result"]["finite"]

port=dict(na=1.4,inner_na=.8,analyzer=[1,0,0],
          receive=dict(source="synthetic",reference_sqrt_W=[1e-4,2e-5],phase_rad=[0,1]))
r=run(collection=port)
print(r["beam"])
assert r["near"]["status"]==r["beam"]["receive"]["status"]=="computed"
assert abs(r["beam"]["balance_error_W"])<1e-14
assert abs(r["beam"]["interference_error_W"])<1e-14

# A host-index layer is a literal gap. Shift all probes into the new origin.
a=run(support_layers=[dict(n=1,thickness_nm=60)],collection=port)
del support["support_layers"]
b=run(gap_nm=75,near_nm=[[7,4,60],[7,4,-100]],collection=port)
for key in ("reflected_W","absorbed_W","transmitted_W"):
    assert abs(a["beam"][key]-b["beam"][key])<1e-14
for x,y in zip(a["beam"]["receive"]["frames"],b["beam"]["receive"]["frames"]):
    assert abs(x["balanced_W"]-y["balanced_W"])<1e-15
for x,y in zip(a["near"]["rows"],b["near"]["rows"]):
    for u,v in zip(x["total"],y["total"]):
        assert abs(complex(*u)-complex(*v))<1e-10
