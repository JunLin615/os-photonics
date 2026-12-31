"""A half-wave witness on glass and unchanged product on a different substrate."""
from os_photonics.study import record, replay
from os_photonics.utilities import guide
from os_photonics.coating_manifest import prepare

job = guide("coating_manifest")["example"]
job["manifest"] = "unit,spectrum\nA,a1\n"
job["min_pass"] = 1
del job["spectra"]["b1"]
p = job["protocol"]
layer = p["design"].pop("candidates")[0]["stack"]["layers"][0]
del layer["n"]
spec = dict(kind="synthetic", source="synthetic deposition", batch="D",
            instrument="ideal", conditions=dict(substrate_n=1), layers=[layer])
header = "site,x_mm,y_mm,weight,layer,material_id,thickness_nm\n"
nk = "material_id,wavelength_nm,n,k\nH,400,2,0\nH,1200,2,0\n"
w = dict(source="synthetic witness", site="W", constants=nk.replace(",2,",",2.5,"),
         thickness=header+"W,0,0,1,0,H,120\n")
job["deposition"] = dict(spec=spec, constants=nk, witnesses=dict(glass=w),
                         thickness={"A":header+"C,0,0,1,0,H,150\n"})
receiver = p["receiver"]
receiver["calibration"]["specimens"][1]["site"] = "C"
for band in receiver["bands"]:
    band["rays"][0]["site"] = "C"
lot, raw = prepare(**job)
assert raw["deposition"]["witnesses"]["glass"]["thickness_nm"] == [120]
job["material_tables"] = dict(quarter=dict(source="synthetic quarter wave",
    witnesses=dict(glass=dict(w,thickness=header+"W,0,0,1,0,H,60\n"))))
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
assert replay(saved,atol=0,rtol=0)["matches"]
a,b = saved["result"]["materials"].values()
assert a["status"] == "pass" and b["status"] == "fail"
def product(r):
    return r["units"][0]["report"]["batch"]["result"]["products"][0]
assert product(a)["bands"] == product(b)["bands"]
assert product(a)["holdout"] == product(b)["holdout"] == "pass"
assert product(b)["fit"] == "fail"
for r, expected in [(a,.04),(b,((2.5**2-1.5)/(2.5**2+1.5))**2)]:
    score = r["units"][0]["report"]["batch"]["result"]["calibration"]["scores"][0]
    assert abs(score["residuals"][0]["predicted"]-expected)<1e-14
