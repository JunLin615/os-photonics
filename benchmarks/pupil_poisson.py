"""Fixed simulation, issue #7 comment 8222796880."""
from numpy.random import default_rng
from math import exp
from os_photonics.pupil_poisson import solve, prepare
from pupil_analyzer import assessment, budget, config, design, frame, reference, SharedMonitor

rng = default_rng(13172)
target = dict(design, target=[dict(u=[.32,.34], v=[.65,.67], incident_W=1)])
patterns = SharedMonitor(**target).recipe()["codes"]
pilot = {key:value for key,value in config.items() if key != "alpha"}
pilot["frames"] = [frame("clear", 2000000, 1)]+[frame(name, 1000000, .95) for name in patterns]
args = dict(alpha=.05, design=target, assessment=assessment, observation=pilot, common_lab_state=True,
            budget=dict(budget, transfer_method="matrix"))


def pair(name, t, c):
    return dict(id=name, T=int(rng.poisson(t)), C=int(rng.poisson(c)))


def scan(state):
    dark = dict(pair("blocked",600,900), duration_ratio=100)
    equal = pair("equal",125006,100009)
    frames = []
    for i,axis in enumerate(([-.6,.8,0],[0,0,1],[.8,.6,0])):
        f = (1+sum(a*b for a,b in zip(state,axis)))/2
        row = pair(str(i), 6+250000*f, 9+200000*(1-f))
        frames.append(dict(row, split="holdout" if i==2 else "fit", analyzer_quv=axis))
    return dict(source="synthetic Poisson", kind="synthetic", stationary=True, simultaneous=True,
                unsaturated=True, linear_poisson=True, dark=dark, equal=equal, frames=frames), f


for q,u,v in ((.6,-.4,.5),(-.5,.7,.2),(.3,.2,-.7)):
    target_counts, truth = scan((q,u,v))
    print(target_counts)
    r = solve(**args, analyzer=target_counts)
    frames = target_counts["frames"]
    changed = frames[:-1]+[dict(frames[-1], T=frames[-1]["T"]+25000)]
    bad = solve(**args, analyzer=dict(target_counts, frames=changed))
    audit = r["result"]["analyzer"]["audit"]
    share = audit["holdout"][0]["share"]
    # Swapping u,v flips Q and leaves U unchanged in the p projection.
    coarse, fine = [reference(-q,u,n) for n in (5,10)]
    print(q,u,v,truth,share,coarse,fine,audit["status"],bad["status"])
    row = r["result"]["joint"]["budget"]["shared_all"]
    print(row)
    assert row["residual_W"][0] <= fine <= row["residual_W"][1]
    assert audit["status"] == "not_excluded" and share[0] <= truth <= share[1]
    assert bad["status"] == "holdout_mismatch"
    assert bad["result"]["analyzer"]["audit"]["holdout"][0]["share"] == share
    assert r["result"]["joint"] == bad["result"]["joint"]
    assert r["status"] == ("below" if fine < 0 else "above")


# Direct single-channel coverage by summing Poisson masses. Omitted tail
# contributes no credit. Use a fixed family size throughout.

for mean in (.1, 1, 6, 9, 40):
    mass = exp(-mean)
    covered = 0.
    for n in range(200):
        study = dict(target_counts, frames=[dict(frames[0], T=n), *frames[1:]])
        a,b = prepare(**study, alpha=.025)["intervals"][2]["T"]
        if a <= mean <= b:
            covered += mass
        mass *= mean/(n+1)
    print("Single T channel", mean, covered)
    assert covered >= 1-.025/10
for changes in (dict(stationary=False), dict(equal=dict(id="equal", T=0, C=0))):
    assert prepare(**dict(target_counts, **changes), alpha=.025)["status"] == "unresolved"
