"""Illustrative plate response from registered thermal cells and constrained axial strain."""
from os_photonics.cubepolar import build, return_focus, read_focus, steady_focus, focus_far

pupil = dict(source="synthetic",power_W=.001,na=1.4,inner_na=.8,origin_xy_nm=[9,15],radial=14)
layers = [dict(n=1.25,thickness_nm=100),dict(n=1.4,thickness_nm=30)]
support = dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil,support_layers=layers)
case = dict(task="array_patch",source="synthetic",periods=[1,1],
            indices=[[[1.4,.04]]],pixel_nm=30,support=support,export_models=True)
packet = build(case,wavelengths_nm=[532])
state = [[.6,0],[0,.8]]
exposures = [dict(weight=1,wavelength_nm=532,ensemble=[[1,*state]])]
optical = dict(source="synthetic",origin_m=[0,0,0],axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
grid = dict(frame="bench",shape=[1,1,3],origin_m=[-15e-9,-15e-9,0],spacing_m=[30e-9]*3)
response = [dict(cells=[[1,1]],dn_per_K=.001,strain=[0,.002],p11=.1,p12=.3),
            dict(cells=[[2,1]],dn_per_K=0,expansion_per_K=.0001,p11=.2,p12=.15)]
data = dict(packet=packet,exposures=exposures,optical=optical,grid=grid,
            source="synthetic",reference_K=300,valid_K=[290,320],slopes_per_K=[[0,0]],
            support_response=response)
mapped = return_focus(**data,temperature_K=[300,305,310])
assert mapped["status"]=="mapped"
assert return_focus(**data,temperature_K=[300,305,325])["status"]=="outside_domain"
hot = build(mapped["request"],wavelengths_nm=[532])
a,b = hot["rows"][0]["support_layers"]
assert abs(a["thickness_nm"]-100.2)<1e-12 and abs(b["thickness_nm"]-30.03)<1e-12
assert abs(a["n"]**-2-1.255**-2-.0006)<1e-14
assert abs(a["n_z"]**-2-1.255**-2-.0002)<1e-14
assert abs(b["n"]**-2-1.4**-2-.0005)<1e-14 and b["n"]==b["n_z"]
def reflected(p):
    return read_focus(p,exposures)["rows"][0]["reflected_W"]
print(a,b,reflected(packet),reflected(hot))
assert abs(reflected(packet)-reflected(hot))>1e-9
assert focus_far(hot,532,state,[dict(side="substrate",na=1.2,azimuth_deg=40)])["status"]=="computed"

# Prescribed thermal response isolates plate feedback from patch heating.
def thermal(req):
    g = req["grid"]
    power = sum(g["generation_W_m3"])*(30e-9)**3
    return dict(grid=g,temperature_K=[300,305,310],environment_W=[power])
result = steady_focus(**dict(data,grid=dict(grid,k_W_mK=1,faces={})),thermal_solve=thermal,
                      max_steps=2,tolerance_K=1e-6,power_tolerance_W=1e-14)
assert result["status"]=="converged" and result["history"][0]["residual_K"]==10
assert reflected(result["packet"])==reflected(hot)

# Compare the empty rear reflection with the independent Berreman kernel.
from math import degrees, asin, pi, sqrt
from os_photonics import solve
for na in (.9,1.2):
    direction = dict(side="substrate",na=na,azimuth_deg=0)
    wave, = focus_far(hot,532,state,[direction])["rows"]
    stack = [dict(n_o=l["n"],n_e=l["n_z"],axis=[0,0,1],thickness_nm=l["thickness_nm"]) for l in (b,a)]
    model = solve(dict(task="oblique",wavelength_nm=532,incident_n=1.5,substrate_n=1,
                       layers=stack,angle_deg=degrees(asin(na/1.5))))["result"]
    omega = hot["rows"][0]["probes"][0]["illumination"]["solid_angle_sr"]
    phase = -.001**.5*1j/sqrt(omega)
    from cmath import exp
    phase *= exp(-2j*pi/532*na*9)
    for j in range(2):
        expected = phase*complex(*state[j])*complex(*model["r"][j][j])
        assert abs(expected-complex(*wave["empty"][j]))<1e-13
