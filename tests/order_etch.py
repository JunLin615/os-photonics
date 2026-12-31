"""Compare analytic rectangle moments with equivalent repeated pixels."""
from os_photonics import order_process, order_bank
from os_photonics.utilities import guide

model=guide("order_bank")["example"]
cell=model.pop("geometry")
cell.update(period_nm=800,period_y_nm=720)
cell["layers"]=[dict(thickness_nm=80, indices=[["a","b"],["b","b"]]),
                dict(thickness_nm=45, indices=[["a","b","a"]])]
model["nodes"][0].update(angle_deg=8,azimuth_deg=25,materials=dict(a=1,b=[1.35,.006]))
model["tolerance"]=.1
receiver=dict(axis=[0,0,1],half_angle_deg=90,lines=[dict(
    wavelength_nm=600,angle_deg=8,azimuth_deg=25,power_W=.001,jones=[[1,0],[0,0]])])
job=dict(model=model,designs={"L":cell},min_width_nm=90,min_depth_nm=40,
         requirements=[dict(receiver=receiver,lower_W=0,upper_W=.001)],
         scenarios=dict(etched=[dict(edges_x_nm=[-200],edges_y_nm=[120],dx_nm=30,dy_nm=-20),{}],
                        collapse=[dict(edges_x_nm=[350]),{}],nominal=[{},{}]))
out=order_process.solve(**job)["records"]["L"]
assert out["collapse"]["status"]=="process_violation"
bank=out["etched"]["bank"]
assert "widths_x_nm" not in cell["layers"][0]
cell["layers"][0].update(shift_x_nm=30,shift_y_nm=-20,
                         indices=[["a","b","b","b"]]*2+[["b"]*4])
ref=order_bank.solve(geometry=cell,**model)
for level in ("coarse","orders"):
    err=order_bank._change(bank["nodes"][0][level],ref["nodes"][0][level])
    print(level,err)
    assert err<1e-11
assert order_bank._change(bank["nodes"][0]["orders"],
                          out["nominal"]["bank"]["nodes"][0]["orders"])>.01
assert out["etched"]["status"]=="pass"
print(out["etched"]["checks"][0]["fine"]["collected_W"])
