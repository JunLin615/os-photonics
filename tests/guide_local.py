"""Two axial stations with independent core and surroundings. Synthetic inputs."""
from os_photonics import hybrid_band, hybrid_heat, archive
from os_photonics.utilities import guide
from tempfile import TemporaryDirectory
from pathlib import Path
import json
import subprocess
import sys

p = guide("hybrid_facet")["example"]
p.pop("wavelength_nm")
p["layers"] = [dict(guide=p["left"],length_nm=250,k_core=.01,k_clad=.001,
                    shape=[1,1,2],padding=[1,1]) for _ in range(2)]
band = dict(parameters=p,frequencies_Hz=["194e12"],min_overlap=.9,source="synthetic")
cold = hybrid_band.solve(**band)
drive = dict(source="synthetic",channels=["left0","right0"],reference_planes_nm=[0,500],
             phase="exp(-iwt)",power_unit="W",
             lines=[dict(frequency_Hz="194e12",incident=[[.005,0],[0,0]])])
target = dict(frame="bench",origin_m=[-750e-9,-330e-9,0],shape=[3,3,4],
              spacing_m=[500e-9,220e-9,125e-9])
law = dict(reference_K=300,valid_K=[290,330],dn_dK=.001,dk_dK=.00001)
laws = [dict(law,clad=dict(law,dn_dK=-.002)) for _ in range(2)]
mapping = hybrid_heat.assemble(report=cold,target=target,keep_weights=True,clad_weights=True,
                               heat_fraction=.5,**drive)
values = [300+(i//9)*2+(10 if i%9==4 else 0) for i in range(36)]
hot = hybrid_heat.return_band(cold=cold,mapping=mapping,temperature_K=values,materials=laws)
for i,layer in enumerate(hot["report"]["tables"][0]["parameters"]["layers"]):
    assert abs(hot["mean_K"][i]-(311+4*i))<1e-10
    assert abs(hot["clad_mean_K"][i]-(301+4*i))<1e-10
    assert abs(layer["guide"]["n_clad"]-(1.44-.002*(1+4*i)))<1e-12
    assert abs(layer["k_clad"]-(.001+.00001*(1+4*i)))<1e-12
assert hot["report"]["samples"][0]["S"]!=cold["samples"][0]["S"]
values[0] = 331
try:
    hybrid_heat.return_band(cold=cold,mapping=mapping,temperature_K=values,materials=laws)
except ValueError as exc:
    assert "domain" in str(exc)
else:
    raise AssertionError("local cladding outlier was averaged away")

settings = dict(target=target,materials=laws,heat_fraction=.5,tolerance_K=1e-7,max_steps=8,
                thermal=dict(k_W_mK=1,faces={"z-":dict(temperature_K=300)}))
args = dict(band=band,settings=settings,receiver=drive,physics_source="os-physics 2ff79c8")
with TemporaryDirectory() as folder:
    path = Path(folder)/"local.zip"
    row = dict(id="local",request=dict(utility="hybrid_loop",arguments=args))
    archive.write(path,[row],source="synthetic")
    run = archive.read(path,"local")["result"]
    assert run["status"]=="converged",run["status"]
    last = run["history"][-1]
    assert last["returned_clad_K"][1]>last["returned_clad_K"][0]>300
    assert abs(last["heat_W"]-last["environment_W"])<1e-14
    reader = Path(__file__).resolve().parents[1]/"examples/read_guide_loop.py"
    data = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path),"local"]))
    assert data["power"]==run["output_power"]
    audit = json.loads(subprocess.check_output([sys.executable,"-I","-S",str(reader),str(path),"local","--audit"]))
    assert audit["excluded_heat_W"]==.5*last["outside_W"]>0
    print(audit)
    check = next(archive.replay(path,atol=0,rtol=0))
    assert check["ok"],check
    print(last,check["compared_numbers"])
