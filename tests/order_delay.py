"""Two synthetic lines at equal opposite detuning from a 600 nm reference."""
import math
from os_photonics import order_process as process

waves = [450,900]
job = dict(lines=[dict(wavelength_nm=w,glass_pupil={}) for w in waves],objectives=dict(mode={}))
level = dict(finite=dict(beam=dict(receivers=[dict(signal_sqrt_W=[1e-4,0])])))
line = dict(selected_W={},levels=[level,level])
row = dict(status="within_tolerance",lines=[line,line])
archive = dict(status="computed",job=job,designs=dict(spot=dict(nominal=row)))
refs = [dict(wavelength_nm=w,reference_sqrt_W=[1e-4,0],phase_rad=0) for w in waves]
frames = {k:dict(objective="mode",output=k,references=refs) for k in ("plus","minus")}
csv = """wavelength_nm,power_W,power_error_W,current_A,current_error_A
450,0,0,1e-10,0
450,1e-6,0,5.001e-7,0
900,1e-6,0,5.001e-7,0
"""
channel = dict(standards_csv=csv,window_A=[0,1e-6],limit_A=1e-6,tolerance_A=0)
contrast = dict(coefficients=dict(plus=1,minus=-1),window_A=[9e-9,21e-9],tolerance_A=0)
def read(n,phase=.1,delay=(-.6,.8),gdd=(-.3,.5)):
    model = dict(reference_nm=600,delay_fs=delay,gdd_fs2=gdd,steps=[n,n])
    out = process.photocurrent(archive,source="synthetic",kind="synthetic",frames=frames,
        channels={k:channel for k in frames},contrasts=dict(D=contrast),
        phase_halfwidth_rad=phase,reference_delay=model)
    item = out["designs"]["spot"]["scenarios"]["nominal"]["contrasts"]["D"]
    assert item["mesh_bound_A"]==0
    print(n,item)
    return item

# D = 20 nA cos(dw*delay) cos(offset + dw²*gdd/2). The maximum is interior.
dw = math.tau*299.792458/1800
low = 2e-8*math.cos(.8*dw)*math.cos(.1+.25*dw**2)
a,b = read(2),read(16)
assert a["status"]=="unresolved" and b["status"]=="pass"
for x,y in zip(a["current_ranges_A"],b["current_ranges_A"]):
    assert x[0]<y[0]<=low and 2e-8<=y[1]<x[1]
fixed = read(1,None,(.3,.3),(.2,.2))
for value in fixed["current_ranges_A"][0]:
    assert math.isclose(value,2e-8*math.cos(.3*dw)*math.cos(.1*dw**2))
# Quadrature on only the blue reference checks the signed phase convention.
for frame in frames.values():
    frame["references"][0]["phase_rad"] = math.pi/2
shifted = read(1,None,(.3,.3),(.2,.2))
expected = 1e-8*(math.cos(-.3*dw+.1*dw**2)-math.sin(.3*dw+.1*dw**2))
assert math.isclose(shifted["current_ranges_A"][0][0],expected)
