"""Export two-sided film ports, compare integrated layer heat to missing current."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import process_film,process_lots,process_table
from os_photonics.utilities import guide

launch = dict(power_W=.001,jones=[[.5,0],[0,.5]],counter_jones=[[0,.5],[.5,0]],coherence=[.3,.4])
stack = dict(substrate_n=dict(source="synthetic glass",samples=[[500,1.49,0],[700,1.51,0]]),
             layers=[dict(n=[2,.15],thickness_nm=44),dict(n=1.7,thickness_nm=100),
                     dict(n=[1.4,.3],thickness_nm=50)])
request = dict(device="film",source="synthetic coating",distance_nm=[47,183],stack=stack,samples=[
    dict(wavelength_nm=600,angle_deg=0),
    dict(wavelength_nm=600,angle_deg=30,launch=launch),
    dict(wavelength_nm=610,angle_deg=42,launch=dict(power_W=.001,jones=[[0,0],[1,0]]))])
out = json.loads(subprocess.check_output([sys.executable,"-BI","-m","os_photonics.process_film"],
                 input=json.dumps(request),text=True))
print(out["loads"])
assert [load["sample_index"] for load in out["loads"]]==[1,2]
for load in out["loads"]:
    a,b,c = load["layer_W"]
    assert a>0 and b==0 and c>0
    np.testing.assert_allclose(load["balance_W"],0,atol=3e-18)
bare = process_film.solve(**dict(request,stack=dict(substrate_n=1.5),samples=request["samples"][:1]))
for channel,sign in zip(bare["converters"],[-1,1,1,1]):
    s,p = channel["samples"][0]["matrix"]
    if channel["quantity"]=="R":
        np.testing.assert_allclose([s[0],p[1]],[[sign*.2,0],[-sign*.2,0]])
    else:
        np.testing.assert_allclose([s[0],p[1]],[[np.sqrt(.96),0]]*2)

# Real process-box export with a fixed synthetic converter attached.
study = guide("process_lots")["example"]
ray = dict(wavelength_nm=600,angle_deg=0,polarization="s")
study["systems"] = [dict(id="bench",source="synthetic",resolution_nm=.25,
    export_table=True,layer_radius_nm=[1],stacks=[dict(id="part",unit="part",
    stack=study["job"]["stacks"][0]["stack"],axes=[0])],rows=[
        dict(id="T",device="part",quantity="T",limits_W=[0,.001],samples=[dict(ray,power_W=.001)])])]
base = process_lots.solve(**study)["systems"][0]["table"]
table = process_table.attach(table=base,converters=out["converters"])
path = dict(launch,port="+",responsivity_A_W=.7,absorb=True,
            steps=[dict(channel="film.front.R",ray=dict(ray,angle_deg=30,polarization="jones"))])
rows = [dict(id="sensor",limits_A=[0,.001],paths=[path])]
response = json.loads(subprocess.check_output([sys.executable,"-IS",process_table.__file__],
                      input=json.dumps(dict(table=table,rows=rows)),text=True))
assert response["acceptance"]=="pass"
np.testing.assert_allclose(response["channels"][0]["predicted_A"],.7*out["loads"][0]["absorbed_W"])
