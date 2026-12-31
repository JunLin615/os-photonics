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
