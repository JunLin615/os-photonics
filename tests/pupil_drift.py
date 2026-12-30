"""Response correlation must survive the joint raw-count check."""
from copy import deepcopy
from os_photonics.pupil_joint import compare


def pair(key,split):
    return dict(id=key,split=split,T=1080000,C=1000000,dark=dict(id="off"+key,T=0,C=0,duration_ratio=10))


meta = dict(source="synthetic constant ratio",kind="synthetic",simultaneous=True,
            independent_poisson=True,unsaturated=True)
main = dict(meta,offsets_nm=[-1,1],photon_anchor_nm=532,mixture_axes=[[1,0,0],[-1,0,0]],
            fixed_shape=True,frames=[dict(pair(key,split),gain_ratio=[1,1],
            efficiency_T=[[.5,.5]]*2,efficiency_C=[[.5,.5]]*2,outside_nm={"tail":[[266,266]]*2})
            for key,split in (("a","fit"),("b","holdout"))])
guard = dict(meta,bands=["core","tail"],fixed_distribution=True,
             frames=[dict(pair(key,split),signal=[[1,1]]*2,reference=[[1,1]]*2)
                     for key,split in (("c","fit"),("d","holdout"))])
args = dict(guard=guard,spectrometer=main,same_distribution=True,main_risk=.01,guard_risk=.01)
drift = dict(source="synthetic",coordinate=[0,.16],main={"a":1,"b":1},guard={"c":1,"d":1})
fit = compare(**args,drift=drift)
assert fit["trial_drift"]=="2/25" and fit["status"]=="not_excluded"
assert fit["holdout"]==[dict(id="d",ratio=[1.,1.]),dict(id="b",share=[.5,.5])]
assert compare(**args)["status"]=="fit_mismatch"
bad = deepcopy(args)
bad["guard"]["frames"][-1]["T"] = 920000
wide = dict(drift,coordinate=[-.16,.16])
assert compare(**bad,drift=dict(wide,shared=False))["status"]=="not_excluded"
relaxed = compare(**bad,drift=wide)
assert relaxed["status"]=="unresolved" and relaxed["joint_weights"] is None
reject = compare(**bad,drift=dict(wide,panels=2))
assert reject["status"]=="holdout_mismatch" and reject["fit_vertices"]==fit["fit_vertices"]
for change in (dict(guard={}),dict(coordinate=[-1,1]),dict(panels=0)):
    try:
        compare(**args,drift=dict(drift,**change))
    except ValueError:
        continue
    raise AssertionError(change)
print("Shared response controls passed")
