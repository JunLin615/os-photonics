"""Compare local limit and a remote coherent reflection to direct fields."""
from os_photonics.aperture_return import solve
from os_photonics.aperture_path import solve as propagate
from os_photonics.utilities import guide

case = guide("aperture_return")["example"]
screen = case["screens"][0]
screen.update(shape=[2,3])
case.update(radiation=dict(polar=8,azimuth=16))
reference = solve(**case)
zero = [0,0]

def diagonal(value):
    return [dict(input=[j,i],output=[j,i],matrix=[[value,zero],[zero,value]])
            for j in range(2) for i in range(3)]

r,t = diagonal(screen.pop("r")),diagonal(screen.pop("t"))
blocks = dict(t_front=t,t_back=t,r_front=r,r_back=r)
spec = dict(source="synthetic",kind="synthetic",n=1,wavelength_nm=500,blocks=blocks)
screen["coupling"] = spec
out = solve(**case)
assert out["status"] == reference["status"] == "converged"
for k in ("transmitted","reflected","radiation"):
    assert out[k]==reference[k]

case["screens"] = [screen]
geometry = {k:v for k,v in screen.items() if k!="coupling"}
front = propagate(**{k:case[k] for k in ("source","frame","plane")},steps=[geometry])["steps"][0]["plane"]
blocks.update(t_front=[],t_back=[],r_back=[],r_front=[
    dict(input=[0,0],output=[1,2],matrix=[[zero,zero],[[0,.5],zero]]),
    dict(input=[1,0],output=[1,2],matrix=[[zero,zero],[zero,[.5,0]]])])
out = solve(**case)
expected = .5j*complex(*front["ex"][0][0])+.5*complex(*front["ey"][1][0])
assert expected != 0
# Reverse emission flips v and row order.
assert out["reflected"]["plane"]["ey"]==[[zero,zero,[-expected.real,-expected.imag]],[zero]*3]
assert out["radiation"]["transmitted_W"]==0
print(expected,out["radiation"]["reflected_W"])
for invalid in (dict(wavelength_nm=499),dict(n=1.2),dict(blocks=dict(blocks,r_front=blocks["r_front"]*2))):
    screen["coupling"] = dict(spec,**invalid)
    try:
        solve(**case)
    except ValueError:
        continue
    raise AssertionError("invalid coupling accepted")
