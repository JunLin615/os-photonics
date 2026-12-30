"""Verify port order, stationary backgrounds and impossible zero-mean counts."""
from os_photonics.slit_raw import check

frame = dict(reference=1,events_per_unit=100,counts=[[401,3],[201,53],[1,103],[201,53]],
             saturated=False)
spec = dict(frame=frame,field=[1,0],dark=[1,3],gains=[2,.5],steps_deg=[0,90,180,270])
case = dict(frames={"test":spec},source="synthetic",alpha=.01,
            auxiliary={"dark":dict(count=0,mean=0)},fixed=True,poisson=True)
q = check(**case)
assert q["bins"]==9 and q["status"]=="not_excluded" and q["deviance"]<1e-22
assert check(**dict(case,fixed=False))["status"]=="unresolved"
bad = check(**dict(case,auxiliary={"dark":dict(count=1,mean=0)}))
assert bad["status"]=="incompatible" and bad["deviance"] is None
assert bad["rejected"][0]["name"]=="dark"
bad = check(**dict(case,frames={"test":dict(spec,field=[-1,0])}))
assert {(r["step"],r["port"]) for r in bad["rejected"]}=={(0,0),(0,1),(2,0),(2,1)}
