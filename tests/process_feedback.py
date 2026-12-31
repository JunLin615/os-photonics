"""Two thermally coupled films under shared illumination, independent Airy fixed point."""
from cmath import exp
from math import pi
from os_photonics import process_feedback,process_film,process_table
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
study["lots"][1]["readings"]["witness"]["value"] = .36
study["job"]["layer_radius_nm"] = [0]
sample = dict(angle_deg=0,wavelength_nm=600)
ray = dict(sample,polarization="jones")
def device(name,k):
    return dict(id=name,unit="A",method="taylor",axes=[None,None],stack=dict(
        substrate_n=1,layers=[dict(n=[1.6,k],thickness_nm=90,bounds_nm=[89,91]),
                              dict(material_id="H",thickness_nm=150,bounds_nm=[150,150])]))
study["systems"] = [dict(id="fresh",source="synthetic",resolution_nm=1,layer_radius_nm=[],
    export_table=True,export_process_boxes=True,stacks=[device("X",.04),device("Y",.08)],
    rows=[dict(id="T",device="X",quantity="T",limits_W=[0,.001],
               samples=[dict(sample,polarization="s",power_W=.001)])])]
films = [dict(device=d,samples=[sample]) for d in "XY"]
bundle = process_film.bind(study=study,system_id="fresh",films=films,enclose=True)
path = dict(power_W=.001,jones=[[1,0],[0,0]],steps=[dict(channel=d+".front.T",ray=ray) for d in "XY"])
laws = []
for d in "XY":
    laws.append(dict(device=d,layer=0,max_rise_K=10,dn_K_inv=.001,dk_K_inv=.0005,expansion_K_inv=.0001))
    laws.append(dict(device=d,layer=1,max_rise_K=10))
matrix = [[30000,0,5000,0],[0]*4,[5000,0,20000,0],[0]*4]
def airy(k,rise,d=90):
    n = 1.6+.001*rise+1j*(k+.0005*rise)
    q = exp(2j*pi*n*d*(1+.0001*rise)/600)
    a = (1-n)/(1+n)
    r,t = a*(1-q*q)/(1-a*a*q*q),(1-a*a)*q/(1-a*a*q*q)
    return abs(t)**2,1-abs(r)**2-abs(t)**2
x = y = 0
for _ in range(24):
    t,a = airy(.04,x)
    u,b = airy(.08,y)
    x,y = 30*a+5*t*b,5*a+20*t*b
expected = .0007*t*u
row = dict(id="out",paths=[dict(path,port="+",responsivity_A_W=.7)],limits_A=[expected-1e-8,expected+1e-8])
request = dict(bundle=bundle,paths=[path],rows=[row],layers=laws,response_K_W=matrix,source="synthetic",steps=7)
out = process_feedback.solve(**request)
print(x,y,expected,out["cells"][0]["history"][-1])
print(process_table.replay(bundle=bundle,rows=[row]),out["receiver"])
assert process_table.replay(bundle=bundle,rows=[row])["acceptance"]=="fail"
assert out["status"]=="enclosed" and out["acceptance"]=="pass"
assert process_table.replay(bundle=out["bundle"],rows=[row])==out["receiver"]
for step in out["cells"][0]["history"]:
    for value,(lo,hi) in zip([x,0,y,0],step["rise_K"]):
        assert lo<=value<=hi
lo,hi = out["receiver"]["cells"][0]["channels"][0]["predicted_A"]
assert lo<=expected<=hi
try:
    process_feedback.solve(**request,max_samples=125)
except ValueError as exc:
    assert "budget" in str(exc)
else:
    raise AssertionError("thermal budget")
laws[0]["max_rise_K"] = .5
bad = process_feedback.solve(**request)
assert bad["acceptance"]=="unresolved" and "bundle" not in bad

# Shared manufacturing offset. Check nonlinear fixed points at both ends.
laws[0]["max_rise_K"] = 10
system = study["systems"][0]
system["layer_radius_nm"] = [.01]
for part in system["stacks"]:
    part["axes"][0] = 0
request["bundle"] = process_film.bind(study=study,system_id="fresh",films=films,enclose=True)
bounded = process_feedback.solve(**request)
assert bounded["status"]=="enclosed"
lo,hi = bounded["receiver"]["cells"][0]["channels"][0]["predicted_A"]
for d in (89.99,90.01):
    x = y = 0
    for _ in range(24):
        t,a = airy(.04,x,d)
        u,b = airy(.08,y,d)
        x,y = 30*a+5*t*b,5*a+20*t*b
    assert lo<=.0007*t*u<=hi
print("manufacturing interval",lo,hi,bounded["acceptance"])

# Same optical cascade with physical material and contact resistances.
request.pop("response_K_W")
request["columns"] = {name:dict(area_m2=1e-10,conductivity_W_mK=[1.,2.],
    contacts_K_W=[2000],front_K_W=None,rear_K_W=10000) for name in "XY"}
column = process_feedback.solve(**request)
assert column["status"]=="enclosed"
print("column rises",column["cells"][0]["history"][-1])
for d in (89.99,90.01):
    x = y = 0
    for _ in range(24):
        t,a = airy(.04,x,d)
        u,b = airy(.08,y,d)
        x = .001*a*(12750+10*d*(1+.0001*x)/3)
        y = .001*t*b*(12750+10*d*(1+.0001*y)/3)
    for value,(lo,hi) in zip([x,.001*a*10375,y,.001*t*b*10375],
                              column["cells"][0]["history"][-1]["rise_K"]):
        assert lo<=value<=hi
