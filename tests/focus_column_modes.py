"""Matched finite-window modal amplitude equals integrated flux / sqrt(input)."""
from os_photonics.focus_feedback import run
from os_photonics.focus_loss import solve
import json

jones = [[.6,0],[0,.8]]
mode = dict(side="front",na=.74,jones=jones,modes=[dict(amplitude=[1,0],offset_nm=[0,0,-80])])
a = dict(source="synthetic",wavelength_nm=532,host_n=1.25,rear_n=1.25,jones=jones,
         support_layers=[dict(thickness_nm=80,n=1.25)],
         glass_pupil=dict(power_W=.002,na=.74,radial=16,azimuth=20))
grid = dict(frame="bench",shape=[3,3,1],origin_m=[-180e-9,-180e-9,-80e-9],
            spacing_m=[120e-9,120e-9,80e-9],k_W_mK=1.,faces={"z-":dict(temperature_K=300)})
data = dict(case=[dict(a,receivers=[mode])],grid=grid,source="synthetic",local_columns=True,
            line_laws=[[{}]],reference_K=300,valid_K=[290,320],tolerance_K=1e-7,power_tolerance_W=1e-14)
out = run(**data)
assert out["status"]=="computed"
ref = solve(**a,near_nm=[[x,y,0] for y in (-120,0,120) for x in (-120,0,120)])
expected = sum(r["poynting_W_m2"][2] for r in ref["rows"])*120e-9**2/.002**.5
reading = out["optical"][0]["receivers"][0]
assert abs(complex(*reading["total_sqrt_W"])-expected)<1e-13
assert abs(out["history"][0]["receiver_W"][0][0]-expected**2)<1e-14
print(expected,reading["total_W"])
# Opposed displacement terms make an odd field. Individual columns carry signal.
mode["modes"] = [dict(amplitude=[s,0],offset_nm=[s*100,0,-80]) for s in (-1,1)]
grid.update(capacity_J_m3K=1e6)
out = run(**data,times_s=[0,1e-9],power_scale=[[2]])
json.dumps(out,allow_nan=False)
assert out["status"]=="computed"
assert out["intervals"][0]["receiver_J"][0][0]<1e-30
del grid["capacity_J_m3K"]
odd = run(**data)["optical"][0]["receivers"][0]
assert max(abs(complex(*v)) for v in odd["column_sqrt_W"])>1e-5
print(odd["total_W"])
# Rear homogeneous null, followed by reflection from a single interface.
rear = dict(side="rear",na=.74,jones=jones)
data["case"] = [dict(a,receivers=[rear])]
null = run(**data)
assert null["status"]=="computed"
assert null["history"][0]["receiver_W"][0][0]<1e-28
# Low NA: reflected tangential field carries signed Fresnel r. Receiver
# offsets chosen to match the auxiliary coherent input defocus exactly.
rear.update(na=.005,modes=[dict(amplitude=[1,0],offset_nm=[0,0,-1e6])])
pupil = dict(a["glass_pupil"],na=.005,modes=[dict(amplitude=[1,0],offset_nm=[0,0,1e6])])
data["case"] = [dict(a,glass_pupil=pupil,host_n=1.6,
                     support_layers=[dict(n=1.6,thickness_nm=80)],receivers=[rear])]
back = run(**data)
assert back["status"]=="computed"
amp = complex(*back["optical"][0]["receivers"][0]["total_sqrt_W"])
inc = solve(**dict(a,glass_pupil=pupil),
            near_nm=[[x,y,-80] for y in (-120,0,120) for x in (-120,0,120)])
pred = (1.25-1.6)/(1.25+1.6)*sum(r["poynting_W_m2"][2] for r in inc["rows"])*120e-9**2/.002**.5
print(amp,pred)
assert abs(amp/pred-1)<2e-5
