"""Two independent probes are needed to distinguish the passing process."""
from os_photonics.coating_manifest import supplement
from os_photonics.lot_probes import decide
from os_photonics.study import record, replay
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\nB,b1\n"
a = job["spectra"]["a1"]
job["spectra"]["b1"] = dict(a, text=a["text"].replace(",36,", ",35,"))
job["exposure_files"][0] += "B,pump,B,synthetic,false,.00064,.00001\n"
p = job["protocol"]
layer = p["design"].pop("candidates")[0]["stack"]["layers"][0]
del layer["n"]
spec = dict(kind="synthetic", source="synthetic deposition", batch="D",
            instrument="ideal", conditions=dict(substrate_n=1), layers=[layer])
text = "site,x_mm,y_mm,weight,layer,material_id,thickness_nm\nC,0,0,1,0,H,150\n"
job["deposition"] = dict(spec=spec, constants="material_id,wavelength_nm,n,k\nH,400,2,0\nH,1200,2,0\n",
                         thickness={"A":text,"B":text})
header = "unit,layer,delta_nm\n"
job["material_tables"] = dict(early=dict(source="synthetic",drift=header+"A,0,50\nB,0,0\n"),
                             late=dict(source="synthetic",drift=header+"A,0,0\nB,0,50\n"))
receiver = p["receiver"]
receiver["calibration"]["specimens"][1]["site"] = "C"
for band in receiver["bands"]:
    band["rays"][0]["site"] = "C"
probe = dict(wavelength_nm=400,angle_deg=0,polarization="s",quantity="R",abs_error=.01)
options = [dict(unit=u,site="C",cost=c,probe=probe) for u,c in zip("ABA",[8,3,2])]
job["decision"] = dict(options=options)
saved = record(dict(utility="coating_manifest",arguments=job),source="synthetic")
d = saved["result"]["decision"]
assert d["pass_count"] == [1,2] and d["plan"] == "separated"
assert d["selected"] == [1,2] and d["cost"] == 5
assert decide(saved=saved, options=options,max_states=2)["plan"] == "over_budget"
assert decide(saved=saved, options=options[:1])["plan"] == "partial"
def observed(unit, value):
    return dict(unit=unit,site="C",spectrum=dict(specimen=unit,source="independent",
        instrument="synthetic",kind="synthetic",wavelength_unit="nm",power_unit="percent",
        text=f"wavelength,angle_deg,polarization,R,abs_error_R\n400,0,s,{value},1\n"))

def follow(a,b):
    req = supplement(saved,verification=[observed("A",a),observed("B",b)],condition_decision=True)
    return record(req,source="synthetic")
after = follow(36,35.5)
assert replay(after,atol=0,rtol=0)["matches"]
assert after["result"]["status"] == "unresolved"
assert after["result"]["decision"]["status"] == "pass"
assert after["result"]["decision"]["active"] == ["baseline"]
assert follow(0,36)["result"]["decision"]["status"] == "fail"
assert follow(0,.1)["result"]["decision"]["status"] == "inconsistent"
