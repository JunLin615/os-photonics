"""Synthetic L guide, transverse temperature gradients and a thermal archive."""
from os_photonics import hybrid_band, hybrid_heat, archive
from os_photonics.utilities import guide
from tempfile import TemporaryDirectory
from pathlib import Path
import math, json, subprocess, sys
import numpy as np

band = guide("hybrid_band")["example"]
band["frequencies_Hz"] = ["194e12"]
p = band["parameters"]
layer = dict(guide=p["left"],length_nm=250,k_core=.01,k_clad=.001,
             shape=[2,2,2],core_mask=[[True,False],[True,True]])
p["layers"] = [layer]
drive = dict(source="synthetic",channels=["left0","left1","right0","right1"],
             reference_planes_nm=[0,0,250,250],phase="exp(-iwt)",power_unit="W",
             lines=[dict(frequency_Hz="194e12",incident=[[.003,0],[0,.002],[.001,0],[0,0]])])
target = dict(frame="bench",origin_m=[-125e-9,-125e-9,0],shape=[2,2,2],
              spacing_m=[125e-9,125e-9,125e-9])
law = dict(reference_K=300,valid_K=[290,330],dn_dK=.002,dk_dK=.00001)
laws = [dict(law,clad=dict(law,dn_dK=-.001))]
def evaluate(inputs,temperatures,local_target=target):
    cold = hybrid_band.solve(**inputs)
    mapping = hybrid_heat.assemble(report=cold,target=local_target,keep_weights=True,clad_weights=True,
                                   column_weights=True,heat_fraction=.5,**drive)
    return hybrid_heat.return_band(cold=cold,mapping=mapping,temperature_K=temperatures,
                                   materials=laws,transverse=True)
a = evaluate(band,[300,310,310,320,302,312,312,322])
b = evaluate(band,[311]*8)
assert np.allclose(a["column_K"],[[301,311,311,321]])
assert np.allclose(a["mean_K"],b["mean_K"]) and np.allclose(a["clad_mean_K"],b["clad_mean_K"])
values = a["report"]["tables"][0]["parameters"]["layers"][0]["column_index"]
assert np.allclose(values,[[3.482,.01001],[1.429,.00111],[3.502,.01011],[3.522,.01021]])
def scatter(r):
    return np.array(r["report"]["samples"][0]["S"])
change = np.max(abs(scatter(a)-scatter(b)))
assert change>1e-4
rot = dict(layer,guide=dict(layer["guide"],angle_rad=math.pi/2))
r = evaluate(dict(band,parameters=dict(p,layers=[rot])),[300,310,310,320,302,312,312,322])
assert np.allclose(r["column_K"],[[311,321,301,311]])

def table(d):
    return dict(source="synthetic",samples=[[1540,3.48+d,.01],[1550,3.48+d,.01]])
spec = dict(model="temperature",temperature_K=300,thermal_index=dict(kind="synthetic",source="synthetic",
            planes=[dict(temperature_K=t,material=table(d)) for t,d in [(300,0),(330,.06)]]))
thermo = dict(layer,guide=dict(layer["guide"],n_core=spec))
thermo.pop("k_core")
saved = laws
laws = [dict(reference_K=300,clad=law)]
q = evaluate(dict(band,parameters=dict(p,layers=[thermo])),[300,310,310,320,302,312,312,322])
samples = q["report"]["samples"][0]["materials"]
assert np.allclose([m["sample"]["index"][0] for m in samples if m["field"]=="column_index"],
                   [3.482,3.502,3.522])
laws = saved
settings = dict(target=target,materials=laws,heat_fraction=.5,tolerance_K=1e-7,max_steps=8,
                transverse=True,save_previous_grid=True,
                thermal=dict(k_W_mK=1,faces={"z-":dict(temperature_K=300)}))
args = dict(band=band,settings=settings,receiver=drive,physics_source="os-physics 2ff79c8")
with TemporaryDirectory() as folder:
    path = Path(folder)/"local.zip"
    row = dict(id="local",request=dict(utility="hybrid_loop",arguments=args))
    archive.write(path,[row],source="synthetic")
    run = archive.read(path,"local")["result"]
    assert run["status"]=="converged" and len(run["history"])>1
    last = run["history"][-1]
    assert last["grid_delta_K"]<=last["residual_K"]
    assert abs(last["heat_W"]-last["environment_W"])<1e-14
    reader = Path(__file__).resolve().parents[1]/"examples/read_guide_loop.py"
    audit = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path),"local","--audit"]))
    assert audit["residual_K"]==last["residual_K"]
    check = next(archive.replay(path,atol=0,rtol=0))
    assert check["ok"],check
    print(change,run["returned"]["column_K"],check["compared_numbers"],audit)
