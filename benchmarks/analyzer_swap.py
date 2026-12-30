"""Fixed simulation, issue #7 comment 8222872302 and 8222976375."""
import argparse
from numpy.random import default_rng
from os_photonics.analyzer_swap import solve, compare
from pupil_analyzer import assessment, budget, config, design, frame, reference, SharedMonitor

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--dark", action="store_true", help="use one shared blocked acquisition")
    blocked = parser.parse_args().dark
else:
    blocked = True
rng = default_rng(6801 if blocked else 51280)
target = dict(design, target=[dict(u=[.32,.34], v=[.65,.67], incident_W=1)])
patterns = SharedMonitor(**target).recipe()["codes"]
pilot = {key:value for key,value in config.items() if key != "alpha"}
pilot["frames"] = [frame("clear", 2000000, 1)]+[frame(name, 1000000, .95) for name in patterns]
args = dict(alpha=.05, design=target, assessment=assessment, observation=pilot, common_lab_state=True,
            budget=dict(budget, transfer_method="matrix"))


def pair(name, t, c):
    return dict(id=name, T=int(rng.poisson(t)), C=int(rng.poisson(c)))


def scan(state):
    if blocked:
        noise = dict(dark=dict(pair("blocked",20000,40000), duration_ratio=10),
                     stable_poisson_background=True)
        t, c = 2000, 4000
    else:
        noise = dict(independent_dark_free=True)
        t, c = 0, 0
    frames = []
    axes = [[-.6,.8,0],[.6,-.8,0],[0,0,1],[.8,.6,0],[1,0,0]]
    for name,axis,n in zip("aAbch",axes,[200000,120000,180000,250000,90000]):
        f = (1+sum(x*y for x,y in zip(state,axis)))/2
        frames.append(dict(pair(name,t+n*1.25*f,c+n*(1-f)), analyzer_quv=axis,
                           split="holdout" if name=="h" else "fit"))
    return dict(source="synthetic independent Poisson",kind="synthetic",frames=frames,
                simultaneous=True,unsaturated=True,common_response=True,
                panels=4,gain_ratio=[.5,2],swap=["a","A"], **noise), f


if __name__ == "__main__":
    for q,u,v in ((.6,-.4,.5),(-.5,.7,.2),(.3,.2,-.7)):
        target_counts, truth = scan((q,u,v))
        print(target_counts)
        r = solve(**args, analyzer=target_counts)
        frames = target_counts["frames"]
        changed = frames[:-1]+[dict(frames[-1], T=frames[-1]["T"]+25000)]
        bad = solve(**args, analyzer=dict(target_counts, frames=changed))
        audit = r["analyzer"]["audit"]
        share = audit["holdout"][0]["share"]
        coarse, fine = [reference(-q,u,n) for n in (5,10)]
        print(q,u,v,truth,share,coarse,fine,audit["status"],bad["status"])
        print(audit["calibrated_ratio"],audit["joint_witness"])
        row = r["joint"]["budget"]["shared_all"]
        print(row)
        assert row["residual_W"][0] <= fine <= row["residual_W"][1]
        assert bad["analyzer"]["audit"]["holdout"][0]["share"] == share
        assert r["joint"] == bad["joint"]
        assert bad["status"] == "holdout_mismatch"
        if blocked:
            wrong = {k:v for k,v in target_counts.items() if k not in ("dark","stable_poisson_background")}
            control = compare(**wrong, independent_dark_free=True, alpha=.025)
            print("Ignoring dark",control["status"],control.get("holdout"))
        assert share[0] <= truth <= share[1] and share[1]-share[0] <= .05
        assert r["status"] == ("below" if fine < 0 else "above")
        witness = audit["joint_witness"]
        s, g = witness["stokes_quv"], witness["gain"]
        assert sum(x*x for x in s) <= 1+1e-12
        assert audit["calibrated_ratio"][0] <= g <= audit["calibrated_ratio"][1]
        for exposure in frames:
            f = (1+sum(x*y for x,y in zip(s,exposure["analyzer_quv"])))/2
            probability = g*f/(1-f+g*f)
            lo,hi = audit["probabilities"][exposure["id"]]
            assert lo-1e-12 <= probability <= hi+1e-12
            if not blocked:
                continue
            for channel, weight in (("T",g*f),("C",1-f)):
                key = exposure["id"]
                mean = witness["dark"][channel]+witness["full_C"][key]*weight
                a,b = audit["on_means"][key][channel]
                assert a-1e-8 <= mean <= b+1e-8
                l,h = audit["dark_mean"][channel]
                assert l <= witness["dark"][channel] <= h
