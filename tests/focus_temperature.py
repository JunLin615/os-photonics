"""Return prescribed thermal cell averages and independently rebuild hot indices."""
from os_photonics.cubepolar import build, read_focus, return_focus

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil)
case = dict(task="array_patch",source="synthetic",periods=[2,1],
            indices=[[[1.4,.04]]],pixel_nm=30,support=support)
cold = build(case,wavelengths_nm=[532])
exposures = [dict(weight=1,wavelength_nm=532,ensemble=[[1,[.6,0],[0,.8]]])]
thermal = dict(source="synthetic",origin_m=[0,0,0],axes_bench=[[0,1,0],[-1,0,0],[0,0,1]])
grid = dict(frame="bench",shape=[1,2,2],origin_m=[-15e-9,-30e-9,0],spacing_m=[30e-9,30e-9,15e-9])
data = dict(packet=cold,exposures=exposures,optical=thermal,grid=grid,temperature_K=[300,304,302,310],
            source="synthetic",reference_K=300,valid_K=[290,320],slopes_per_K=[[.001,.002]])
returned = return_focus(**data)
assert returned["status"]=="mapped",returned
assert abs(returned["pairing_error_W_K"])<1e-18
for site,mean,std in zip(returned["temperature_field"]["sites"],[301,307],[1,3]):
    assert abs(site["temperature_K"]-mean)<1e-10 and abs(site["std_K"]-std)<1e-10
hot = build(returned["request"],wavelengths_nm=[532])
manual = build(dict(case,indices=[[[1.401,.042],[1.407,.054]]],periods=[1,1]),wavelengths_nm=[532])
def loss(packet):
    return read_focus(packet,exposures)["device"]["ledger"]["absorption_W"]
print(loss(cold),loss(hot),loss(manual),returned["pairing_error_W_K"])
assert loss(hot)>loss(cold) and abs(loss(hot)-loss(manual))<1e-18
assert return_focus(**dict(data,packet=hot))["request"]==returned["request"]
assert return_focus(**dict(data,valid_K=[300,305]))["status"]=="outside_domain"
cut = return_focus(**dict(data,grid=dict(grid,shape=[1,2,1]),temperature_K=[300,304]))
assert cut["status"]=="incomplete" and "request" not in cut

# Two distinct thermal dispersions coincide at the cold wavelength.
def material(slope):
    planes = [dict(temperature_K=t,material=dict(source="synthetic",samples=[
        [500,1.368,.04+delta],[600,1.468,.04+delta]]))
        for t,delta in [(300,0),(305,5*slope),(320,8*slope)]]
    return dict(model="temperature",temperature_K=300,
                thermal_index=dict(kind="synthetic",source="synthetic",planes=planes))

table = dict(case,thermal_tables=True,indices=[["a","b"]],periods=[1,1],materials=dict(a=material(.002),b=material(.004)))
initial = build(table,wavelengths_nm=[532])
mapped = return_focus(**dict(data,packet=initial,slopes_per_K=[[0,0]]))
updated = build(mapped["request"],wavelengths_nm=[532])
a,b=updated["rows"][0]["thermal_sites"]
assert a["material"]=="a" and b["material"]=="b"
assert b["thermal_sample"]["bracket_K"]==[305,320]
assert abs(b["thermal_sample"]["upper_weight"]-2/15)<1e-12
reference=build(dict(table,indices=[[[1.4,.042],[1.4,.0616]]]),wavelengths_nm=[532])
assert abs(loss(updated)-loss(reference))<1e-18
print(loss(initial),loss(updated),loss(reference))

# Disjoint cubes move outward in local x and away from glass.
# Check against a static patch with one omitted tile and a larger gap.
motion = [[0,-15e-9,-2e-9],[0,15e-9,-2e-9]]*2
displaced = return_focus(**dict(data,slopes_per_K=[[0,0]],displacement_m=motion))
moved = build(displaced["request"],wavelengths_nm=[532])
static = build(dict(case,periods=[3,1],missing=[[1,0]],support=dict(support,gap_nm=2)),wavelengths_nm=[532])
assert abs(loss(moved)-loss(static))<1e-18
for site,x in zip(read_focus(moved,exposures)["device"]["sites"],[-30,30]):
    assert abs(site["optical_center_nm"][0]-x)<1e-12
    assert site["center_nm"][0]==x/2
print(loss(moved),loss(static))
