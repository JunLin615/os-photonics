"""Point-sampled integration should recover a uniform aperture under refinement."""
from os_photonics.slit_samples import check
from os_photonics.slit_solve import check as uniform
from os_photonics.utilities import guide

q = guide("slit_direction")["example"]["study"]
del q["correlated"]
for row in q["readings"]:
    del row["weight"]
c = dict(radius_nm=q["radius_nm"],n=q["n"],
         groups={row["group"]:dict(gain=[1,0],offset_deg=0) for row in q["readings"]})
truth = uniform(study=q,candidate=c)
for row,pred in zip(q["readings"],truth["predicted"]):
    row["observed"] = pred
samples = [dict(x=i/8-1,weight=[0,1 if i in (0,16) else 4 if i%2 else 2]) for i in range(17)]
case = dict(study=q,candidate=c,force_counter=[0,1],irradiance_W_m2=1000,samples=samples)
out = check(**case)
assert out["status"]=="not_excluded" and max(out["errors"])<1e-10
for bad in (dict(samples=[]),dict(samples=[dict(x=0,weight=[0,0])]),
            dict(samples=[dict(x=-1.1,weight=[0,1])]),dict(candidate=dict(c,radius_nm=143))):
    try:
        check(**dict(case,**bad))
    except ValueError:
        pass
    else:
        raise AssertionError("invalid quadrature or witness")

from os_photonics.slit_samples import propose
query = dict(case)
del query["candidate"]
proposal = propose(**query)
assert proposal["status"]=="not_excluded"
assert check(**query,candidate=proposal["candidate"])==proposal["replay"]
assert propose(**query,force_window_N=[1e-18,2e-18])["status"]=="unresolved"
