"""Common pre-dark gain drift in main and guard, #7 comment 8225854363."""
from copy import deepcopy
from fractions import Fraction
import json
import sys
import numpy as np
from os_photonics.pupil_joint import compare,solve
from pupil_joint import coefficients,generate,oracle,line,draw,outside


def response(role,row):
    if role=="main":
        return coefficients(row)
    return np.array([
        [values[0]]*8+values[1:] for values in (row["signal"],row["reference"])])


def data(name,d,seed):
    rng = np.random.default_rng(seed)
    case,share,ratio = generate(np.random.default_rng(7411),name)
    drift = dict(source="synthetic calibrated alternate slopes",coordinate=[-.04,.04],
                 main={},guard={},panels=8)
    powers = np.array([0,.245,.245,0,.245,0,0,.245,.02*(name=="blue"),.02*(name=="red")])
    for instrument,role,sign in (("spectrometer","main",1),("guard","guard",-1)):
        for i,row in enumerate(case[instrument]["frames"]):
            slope = sign*(-1)**i
            key = row["id"]
            drift[role][key] = slope
            t,c = response(role,row).mean(axis=2)@powers
            if row["split"]=="holdout":
                assert abs((t/(t+c) if role=="main" else t/c)-(share if role=="main" else ratio))<1e-10
            row.update(draw(rng,key,t*(1+slope*d),c))
    case.update(drift=drift)
    return case,share,ratio


def replay(case,audit):
    powers = np.array([float(Fraction(v)) for v in audit["joint_weights"]])
    d = float(Fraction(audit["trial_drift"]))
    assert powers.min()>=0 and abs(powers.sum()-1)<1e-12
    for role,name,report in (("main","spectrometer",audit),("guard","guard",audit["guard"])):
        for row in case[name]["frames"]:
            key = row["id"]
            gain = 1+case["drift"][role][key]*d
            rates = np.einsum("ijk,j->ik",response(role,row),powers)
            rates[0] *= gain
            low,high = 0,np.inf
            for port,(x,y) in zip("TC",rates):
                counts = report["counts"][key]
                a,b = counts["on_means"][key][port]
                c,e = counts["dark_mean"][port]
                low,high = max(low,(a-e)/y),min(high,(b-c)/x)
            assert low<=high*(1+1e-10)


if __name__=="__main__":
    core = oracle(16,5)[1]
    assert abs(core-oracle(8,3)[1])<1e-10
    for name,d,seed in (("blue",.015,7661),("red",-.015,7662)):
        case,share,ratio = data(name,d,seed)
        if "--export" in sys.argv:
            print(json.dumps(case))
            break
        truth = .98*core+.02*line(outside[name][0],8)
        request = dict(spectrometer=case["spectrometer"],guard=case["guard"],
                       main_risk=.02,guard_risk=.01,same_distribution=True)
        for label,change in (("known",dict(coordinate=[d,d],panels=1)),("zero",dict(coordinate=[0,0],panels=1)),
                             ("free",dict(shared=False,panels=1))):
            check = compare(**request,drift=dict(case["drift"],**change))
            print(name,label,check["status"],check.get("band_fractions"),flush=True)
            if label=="known":
                replay(case,check)
        for n in (1,4,8):
            case["drift"]["panels"] = n
            result = solve(**case)
            audit = result["spectrum"]
            print(name,n,result["status"],result.get("residual_W"),audit.get("trial_drift"),
                  audit.get("holdout"),audit.get("band_fractions"),flush=True)
            assert result["residual_W"][0]<=truth<=result["residual_W"][1]
            for (a,b),p in zip(audit["band_fractions"],(.98,.02*(name=="blue"),.02*(name=="red"))):
                assert a<=p<=b
            if audit.get("joint_weights"):
                replay(case,audit)
            ok = result["status"]==("below" if truth<0 else "above")
            for row,key,p,width in zip(audit["holdout"],("ratio","share"),(ratio,share),(.003,.05)):
                a,b = row[key]
                assert a<=p<=b
                ok &= b-a<=width
            print("Pass",ok,flush=True)
        bad = deepcopy(request)
        bad["guard"]["frames"][-1]["T"] += 1000000
        rejected = compare(**bad,drift=case["drift"])
        assert rejected["status"]=="holdout_mismatch" and rejected["fit_vertices"]==audit["fit_vertices"]
