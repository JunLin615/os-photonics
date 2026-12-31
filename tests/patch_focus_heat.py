"""Compare offline absorbed watts and thermal projection against fresh solves."""
from os_photonics import solve
from os_photonics.cubepolar import build, read_focus

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15])
support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil)
case = dict(task="array_patch",source="synthetic",periods=[2,1],missing=[[0,0,1]],
            layers=[dict(indices=[[[1.4,.04]]]),dict(indices=[[[1.55,.08]]])],
            pixel_nm=30,support=support)
packet = build(case,wavelengths_nm=[532,550])
exposures = [dict(weight=p,wavelength_nm=w,ensemble=[[1,*j]]) for p,w,j in
             [(.4,532,[[.6,0],[0,.8]]),(.6,550,[[0,1],[0,0]])]]
reply = read_focus(packet,exposures)
device = reply["device"]
assert device["status"]=="computed",reply
thermal = dict(source="synthetic",origin_m=[0,0,0],axes_bench=[[0,1,0],[-1,0,0],[0,0,1]],
               local_conversion=dict(source="synthetic",layer_fractions=[.3,.7],overrides=[dict(at=[1,0,0],value=.6)]))
def project(d):
    return solve(dict(thermal,task="voxelheat",device=d,sheet_z_m=30e-9))["result"]

offline = project(device)
direct = [project(dict(case,wavelength_nm=e["wavelength_nm"],support=dict(
          support,polarization=e["ensemble"][0][1:]))) for e in exposures]
for key in ("volume","heat"):
    assert offline[key]["points_m"]==direct[0][key]["points_m"]
    for i,value in enumerate(offline[key]["power_W"]):
        assert abs(value-sum(e["weight"]*r[key]["power_W"][i] for e,r in zip(exposures,direct)))<1e-16
grid = dict(frame="bench",shape=[1,2,2],origin_m=[-15e-9,-30e-9,0],spacing_m=[30e-9]*3)
output = solve(dict(task="volumegrid",optical=dict(thermal,device=device),grid=grid))["result"]
assert output["grid"] and abs(output["mapped_W"]-offline["heat"]["total_W"])<1e-18
print(device["ledger"]["absorption_W"],offline["heat"]["total_W"],output["mapped_W"])
partial = read_focus(packet,[exposures[0],dict(exposures[1],wavelength_nm=570)])["device"]
assert partial["status"]=="partial"
for bad in [partial,dict(device,sites=device["sites"]*2)]:
    try:
        project(bad)
    except ValueError:
        continue
    raise AssertionError("accepted incomplete or duplicated heat")

# Repeated exposures share one spectral coefficient. Order of input
# calibration records is immaterial. Compare against separate heat solves.
lines = [dict(thermal["local_conversion"],wavelength_nm=532),
         dict(source="synthetic second",wavelength_nm=550,layer_fractions=[.8,.1])]
thermal["local_conversion"] = dict(spectrum=lines[::-1])
repeated = read_focus(packet,[dict(exposures[0],weight=.2),exposures[1],dict(exposures[0],weight=.2)])["device"]
assert repeated["wavelengths_nm"]==[532,550]
spectral = project(repeated)
assert spectral["conversion"]["wavelengths_nm"]==[532,550]
for bad in [lines[:1],lines[:1]*2]:
    thermal["local_conversion"] = dict(spectrum=bad)
    try:
        project(repeated)
    except ValueError:
        continue
    raise AssertionError("accepted missing or repeated coefficient")
thermal["local_conversion"] = dict(source="synthetic second",layer_fractions=[.8,.1])
second = project(dict(case,wavelength_nm=550,support=dict(support,polarization=exposures[1]["ensemble"][0][1:])))
for i,v in enumerate(spectral["volume"]["power_W"]):
    assert abs(v-.4*direct[0]["volume"]["power_W"][i]-.6*second["volume"]["power_W"][i])<1e-16
print(spectral["heat"]["total_W"],spectral["conversion"]["total_other_W"])
