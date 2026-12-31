"""Cross-check local readout and ensure validation cannot condition the prediction."""
from math import radians, tan
from os_photonics import wedge, wedge_lot
from os_photonics.utilities import guide

job = guide("wedge_lot")["example"]
lot = wedge_lot.solve(**job)
assert lot["fit"] == [[.40625,.6015625]] and len(lot["undecided"]) == 2
assert lot["holdout"]["status"] == lot["system"]["status"] == "pass"
print(lot["fit"],lot["undecided"],lot["holdout"],lot["system"])
b = lot["sites"]["B"]
assert b["thickness_nm"] == [77,92]
d = 60000+1e6*tan(radians(.08))
assert abs(b["substrate_thickness_nm"]-d)<1e-9
for j,w in enumerate((532,660)):
    settings = job["spec"]["conditions"]
    p = (w-500)/200
    run = dict(settings,source="synthetic",coherence=[.5],substrate_thickness_nm=d,
               beams=[settings["beams"][j]],substrate_n=1.501-.001*p,
               layers=[dict(n=[2-.05*p,.01],thickness_nm=77)],
               back_layers=[dict(n=1.32-.01*p,thickness_nm=92)])
    raw = wedge.solve(**run)["cases"][0]["slit_T_W"]
    channel = b["channels"][("pump","signal")[j]]
    assert abs(sum(v/2**i for i,v in enumerate(channel["coefficients_W"]))-raw)<1e-16
    if j:
        holdout = b["channels"]["o2"]
        assert abs(sum(v/2**i for i,v in enumerate(holdout["coefficients_W"]))-.6*raw)<1e-16

fit,holdout = job["observations"]
conflict = wedge_lot.solve(**dict(job,observations=[fit,dict(holdout,reading_W=0)]))
assert conflict["holdout"]["status"] == "fail"
for key in ("fit","excluded","undecided","system"):
    assert conflict[key] == lot[key]
empty = wedge_lot.solve(**dict(job,observations=[dict(fit,reading_W=0),holdout]))
assert empty["system"]["status"] == empty["holdout"]["status"] == "inconsistent_fit"
assert empty["excluded"] == [[0,1]] and not empty["fit"]
prior = wedge_lot.solve(**dict(job,observations=[]))
assert prior["fit"] == [[0,1]]
assert prior["system"]["status"] == "fail" and prior["holdout"]["status"] == "absent"
for bad in (dict(id="o1"),dict(site="unregistered"),dict(atol_W=-1)):
    try:
        wedge_lot.solve(**dict(job,observations=[fit,dict(holdout,**bad)]))
    except ValueError:
        continue
    raise AssertionError(bad)
