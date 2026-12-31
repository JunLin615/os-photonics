"""Shared-edge cancellations and joint extrema absent from individual challenges."""
from os_photonics import order_domain
from os_photonics.utilities import guide

model=guide("order_bank")["example"]
device=model.pop("geometry")
device["period_nm"]=480
receiver=dict(axis=[0,0,1],half_angle_deg=90,lines=[dict(
    wavelength_nm=600,angle_deg=19,azimuth_deg=31,power_W=.001,jones=[[1,0],[0,0]])])
job=dict(model=model,designs={"L":device},min_width_nm=130,min_depth_nm=75,
         requirements=[dict(receiver=receiver,lower_W=0,upper_W=.001)],
         modes=dict(etch=[dict(edges_x_nm=[10,-10],edges_y_nm=[2,-2],depth_nm=-2)],
                    overlay=[dict(edges_x_nm=[20,4],edges_y_nm=[6,6],depth_nm=1)]),
         points=dict(nominal=dict(etch=0,overlay=0),only_etch=dict(etch=1,overlay=0),
                     only_shift=dict(etch=0,overlay=1)))
out=order_domain.solve(**job)
assert out["sampled"]["shortlist"]==["L"] and out["candidates"]==[]
info=out["limits"]["L"]
assert info["exact_scale"]=="5/6"
assert info["features"][2]["range_nm"]==[124,196]
assert info["features"][5]["range_nm"]==[141,149]
assert info["features"][2]["minimum_at"]==dict(etch=1,overlay=1)
job["points"]={"worst":info["features"][2]["minimum_at"]}
out=order_domain.solve(**job)
assert out["sampled"]["records"]["L"]["worst"]["status"]=="process_violation"
job["min_width_nm"]=124
assert order_domain.solve(**job)["candidates"]==["L"]
strip=dict(period_nm=600,layers=[dict(segments=[[100,"a"],[500,"b"]],thickness_nm=100)])
info=order_domain._limits("rcwa",strip,dict(a=[dict(edges_nm=[.3])],b=[dict(edges_nm=[-.1])]),99.7,80)
assert info["exact_scale"]=="3/4"
