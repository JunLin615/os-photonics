"""Optional installed LP solver. The concrete JSON replay needs only Node and Python."""
import json
import subprocess
import sys
from os_photonics.slit_family import bound
from os_photonics.slit_solve import compare, check
from os_photonics.utilities import guide

q = guide("slit_family")["example"]
for row in q["readings"]:
    del row["weight"]
r = compare(study=q)
assert r["check"]["upper"]>q["error"]
weighted = [dict(row,weight=w) for row,w in zip(q["readings"],r["weights"])]
assert bound(**dict(q,readings=weighted)) == r["projection"]
c = dict(radius_nm=q["radius_nm"],n=q["n"],
         groups={row["group"]:dict(gain=[1,0],offset_deg=0) for row in q["readings"]})
for row,prediction in zip(q["readings"],check(study=q,candidate=c)["predicted"]):
    row["observed"] = prediction
r = compare(study=q)
assert r["status"]=="not_excluded" and r["check"]["upper"] < 1e-6
request = dict(study=q,candidate=r["candidate"])
assert json.loads(subprocess.check_output([sys.executable,"-I","-m","os_photonics.slit_solve"],
                  input=json.dumps(request),text=True))==r["check"]
for bad in (dict(c,radius_nm=142.101),dict(c,n=[1.5,.009]),dict(c,groups={})):
    try:
        check(study=q,candidate=bad)
    except ValueError:
        continue
    raise AssertionError("accepted invalid witness")

shared = {name:"common" for name in c["groups"]}
for field,key,bad in (("gain","gain_links",[1.0005,0]),("offset_deg","offset_links",.01)):
    linked = dict(q,**{key:shared})
    candidate = compare(study=linked)["candidate"]
    groups = list(candidate["groups"].values())
    assert groups[0][field] == groups[1][field]
    groups[0][field] = bad
    try:
        check(study=linked,candidate=candidate)
    except ValueError:
        pass
    else:
        raise AssertionError("accepted broken link")
    check(study=q,candidate=candidate)
