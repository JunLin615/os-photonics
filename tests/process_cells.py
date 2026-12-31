"""Raw drift calibration to per-cell phase, heat and standalone current."""
from cmath import exp
import json
from math import pi
import subprocess
import sys
from os_photonics import process_table, process_film
from os_photonics.utilities import guide

study = guide("process_lots")["example"]
for lot in study["lots"]:
    del lot["readings"]
study["models"][1]["indices"]["H"] = [2,.05]
study["job"]["stacks"][0]["method"] = "taylor"
study["job"]["layer_radius_nm"] = [0]
study["shared_instruments"] = [dict(id="M",source="synthetic",gain_counts=[900,1100],
                                    dark_counts=[0,100],drift_counts_s=[3,3])]
study["raw_csv"] = dict(source="synthetic timed detector",text="""acquisition,instrument,time_s,lot,row,power,counts,error_counts
zero,M,0,,,0,20,0
open,M,0,,,1,1020,0
a,M,0,A,witness,,360,30
b,M,10,B,witness,,390,30
c,M,20,C,witness,,420,30
""")
stack = dict(substrate_n=1,layers=[dict(material_id="H",thickness_nm=75,bounds_nm=[65,85])])
sample = dict(wavelength_nm=600,angle_deg=0)
ray = dict(sample,polarization="s")
device = dict(id="part",unit="A",stack=stack,axes=[0],method="taylor",layer_errors_nm=[[1,2]],
              index_errors=[dict(axis="film",delta_n=.04,delta_k=.02)])
system = dict(id="new",source="synthetic",resolution_nm=1,layer_radius_nm=[1],
              scale_range=[.98,1.02],error_axes=[dict(id="film",source="synthetic",resolution=1)],
              stacks=[device],export_table=True,export_process_boxes=True,
              rows=[dict(id="R",device="part",quantity="R",limits_W=[0,.001],
                         samples=[dict(ray,power_W=.001)])])
study["systems"] = [system]
launch = dict(power_W=.001,jones=[[.5,.5],[0,0]],counter_jones=[[.5,.5],[0,0]])
args = dict(study=study,system_id="new",films=[dict(device="part",samples=[dict(sample,launch=launch)])])
bundle = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.process_film"],
                                         text=True,input=json.dumps(args)))
model, = bundle["data"]["base"]["models"]
assert model["id"]=="2"
witness = bundle["data"]["evidence"]["models"][1]["shared_training"]["witness"]
assert witness["calibration"][0]["gain_counts"]==1000 and set(witness["boxes"])=={"A","B"}
path = dict(launch,absorb=True,steps=[dict(channel="part.front.R",ray=dict(ray,polarization="jones"))],
            port="+",responsivity_A_W=.7)
rows = [dict(id="monitor",paths=[path],limits_A=[0,.001]),*system["rows"]]
out = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                 text=True,input=json.dumps(dict(bundle=bundle,rows=rows))))
assert out["acceptance"]=="unresolved" and out["scope"]=="centers"
assert len(out["cells"])==len(bundle["data"]["cells"])==16
for exported,cell in zip(bundle["data"]["cells"],out["cells"]):
    f,u,z,e = cell["point"]
    n = (2+.04*z)+1j*(.05+.02*z)
    phase = exp(2j*pi*n*(75*f+u+e)/600)
    a = (1-n)/(1+n)
    r = a*(1-phase**2)/(1-a*a*phase**2)
    t = (1-a*a)*phase/(1-a*a*phase**2)
    film, = exported["films"]
    for channel,v in zip(film["converters"],(r,t,r,t)):
        assert abs(complex(*channel["samples"][0]["matrix"][0][0])-v)<1e-14
    loss = .001*(1-abs(r+t)**2)
    assert abs(loss-film["loads"][0]["layer_W"][0])<3e-18
    current,power = cell["channels"]
    assert all(abs(x-.7*loss)<3e-18 for x in current["predicted_A"])
    assert power["predicted_W"][0]<=.001*abs(r)**2<=power["predicted_W"][1]
print(witness,min(c["channels"][0]["predicted_A"][0] for c in out["cells"]),
      max(c["channels"][0]["predicted_A"][1] for c in out["cells"]))
try:
    process_film.bind(**args,max_samples=15)
except ValueError as err:
    assert "budget" in str(err)
else:
    raise AssertionError("budget ignored")
bundle["data"]["cells"].reverse()
try:
    process_table.replay(bundle=bundle,rows=rows)
except ValueError:
    pass
else:
    raise AssertionError("changed cells")

# Enclose all independent manufacturing corners, including complex-index
# shifts. Check that both partner errors reach the standalone absorption.
from itertools import product
bundle = process_film.bind(**args,enclose=True)
out = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                 text=True,input=json.dumps(dict(bundle=bundle,rows=rows))))
assert out["scope"]=="continuous" and out["acceptance"]=="pass"
for exported,cell,box in zip(bundle["data"]["cells"],out["cells"],model["process_boxes"]):
    lo,hi = cell["channels"][0]["predicted_A"]
    film, = exported["films"]
    for f,u,z,e in product(*box):
        n = (2+.04*z)+1j*(.05+.02*z)
        phase = exp(2j*pi*n*(75*f+u+e)/600)
        a = (1-n)/(1+n)
        r = a*(1-phase**2)/(1-a*a*phase**2)
        t = (1-a*a)*phase/(1-a*a*phase**2)
        for c,v,err in zip(film["converters"],(r,t,r,t),film["process_radii"][0]):
            assert abs(complex(*c["samples"][0]["matrix"][0][0])-v)<=err
        assert lo<=.0007*(1-abs(r+t)**2)<=hi
        left,right = film["loads"][0]["layer_ranges_W"][0]
        assert left<=.001*(1-abs(r+t)**2)<=right
print("last cell",lo,hi)
assert process_table.replay(bundle=bundle,rows=[dict(rows[0],limits_A=[0,.0001])])["acceptance"]=="unresolved"

# Unequal exterior media, oblique s/p. Independent characteristic matrix
# on the corners of the two independent thickness intervals.
import cmath
from math import sin,radians
system.update(scale_range=[1,1],layer_radius_nm=[.05],error_axes=[])
device.pop("index_errors")
device.update(axes=[0,None],layer_errors_nm=[[0,0],[-.05,.05]])
stack.update(substrate_n=1.5)
stack["layers"].append(dict(n=1.4,thickness_nm=110,bounds_nm=[109,111]))
args["films"][0]["samples"] = [dict(sample,angle_deg=39)]
bundle = process_film.bind(**args,enclose=True)
film, = bundle["data"]["cells"][0]["films"]
print("oblique",film["process_radii"])
for s,d,p,side in product((-.05,.05),(-.05,.05),(0,1),(0,1)):
    h = sin(radians(39))
    def admittance(n):
        q = cmath.sqrt(n*n-h*h)
        return n*n/q if p else q
    a,b = [admittance(n) for n in ((1.5,1) if side else (1,1.5))]
    layers = [(2+.05j,75+s),(1.4,110+d)]
    E,H = 1,b
    for n,t in layers if side else layers[::-1]:
        y = admittance(n)
        delta = 2*pi*t*cmath.sqrt(n*n-h*h)/600
        c,v = cmath.cos(delta),-1j*cmath.sin(delta)
        E,H = c*E+v*H/y,c*H+v*y*E
    for j,value in enumerate(((-1)**p*(E-H/a)/(E+H/a),2*cmath.sqrt(b/a)/(E+H/a))):
        k = 2*side+j
        nominal = complex(*film["converters"][k]["samples"][0]["matrix"][p][p])
        assert abs(value-nominal)<=film["process_radii"][0][k]<.01

# Two lossy layers. Compute tangential E,H from interface transfer,
# then the two absorbed powers from differences of Poynting flux.
stack["layers"][1]["n"] = [1.4,.08]
launch = dict(power_W=.001,jones=[[.5,0],[0,.5]],counter_jones=[[0,.5],[.5,0]],coherence=[.3,.4])
args["films"][0]["samples"][0]["launch"] = launch
bundle = process_film.bind(**args,enclose=True)
load = bundle["data"]["cells"][0]["films"][0]["loads"][0]
print("heat",load)
for s,d in product((-.05,0,.05),repeat=2):
    heat = [0,0]
    for p in (0,1):
        a,b = admittance(1),admittance(1.5)
        def back(E,H):
            states = [(E,H)]
            for n,t in [(1.4+.08j,110+d),(2+.05j,75+s)]:
                y = admittance(n)
                delta = 2*pi*t*cmath.sqrt(n*n-h*h)/600
                c,v = cmath.cos(delta),-1j*cmath.sin(delta)
                E,H = c*E+v*H/y,c*H+v*y*E
                states.append((E,H))
            return states[::-1]
        (u,v),_,_ = back(1,b)
        (x,y),_,_ = back(1,-b)
        for sign,weight in [(1,.75),(-1,.25)]:
            front = (.5 if not p else -.5j)/cmath.sqrt(a)
            rear = sign*(.6+.8j)*(.5j if not p else .5)/cmath.sqrt(b)
            outgoing = (2*front-rear*(x+y/a))/(u+v/a)
            flux = [(E*H.conjugate()).real for E,H in back(outgoing+rear,b*(outgoing-rear))]
            for i in (0,1):
                heat[i] += .001*weight*(flux[i]-flux[i+1])
    for val,center,(lo,hi) in zip(heat,load["layer_W"],load["layer_ranges_W"]):
        assert 0<lo<=val<=hi<.001
        if s==d==0:
            assert abs(val-center)<1e-18

# A copy of the reader receives no original launch or optical kernel.
sample = args["films"][0]["samples"][0]
sample.pop("launch")
args["films"][0]["heat_basis"] = True
bundle = process_film.bind(**args,enclose=True)
assert not bundle["data"]["cells"][0]["films"][0]["loads"]
requests = [dict(device="part",sample_index=0,launch=dict(launch,power_W=w)) for w in (.0004,.0006)]
out = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                 text=True,input=json.dumps(dict(bundle=bundle,illuminations=requests))))
offline = out["cells"][0]["loads"]["part"]
print(offline)
for a,b,(lo,hi) in zip(load["layer_W"],offline["layer_W"],offline["layer_ranges_W"]):
    assert abs(a-b)<1e-18 and 0<lo<=a<=hi<.001
