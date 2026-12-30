"""Finite science analyzer and independent roll, #7 comment 8224402048."""
from copy import deepcopy
from math import cos, radians, sin
import numpy as np
from os_photonics.pupil_joint import solve, compare
from pupil_joint import generate, line, oracle, outside
from pupil_roll import calibration


def analyzer(angle):
    a = radians(angle)
    # Pass the main linear component with probability .99 and its
    # orthogonal complement with probability .01.
    plus = .99*cos(a)**2+.01*sin(a)**2
    minus = .99*sin(a)**2+.01*cos(a)**2
    return lambda q: ((1+q)*plus+(1-q)*minus)/2


if __name__=="__main__":
    rng = np.random.default_rng(7433)
    core = oracle(16,5)[1]
    assert abs(core-oracle(8,3)[1]) < 1e-10
    successes = 0
    for name,angle in (("blue",7),("red",-12)):
        case,share,ratio = generate(rng,name,analyzer(angle))
        alignment,reference = calibration(angle)
        wl = outside[name][0]
        assert abs(line(wl,8)-line(wl,4))<1e-10
        truth = .98*core+.02*line(wl,8)
        options = dict(alignment=alignment,visibility=[.975,.985])
        result = solve(**case,**options)
        audit = result["spectrum"]
        print(name,angle,truth,result.get("residual_W"),result["status"],audit.get("trial_roll_deg"),
              share,ratio,audit.get("holdout"),reference,audit["alignment"]["holdout"],flush=True)
        lo,hi = result["residual_W"]
        a,b = audit["alignment"]["holdout"][0]["share_hull"]
        assert a<=reference<=b and lo<=truth<=hi
        assert any(x<=angle<=y for x,y in audit["alignment"]["absolute_deg"])
        ok = result["status"]==("below" if truth<0 else "above")
        for held,key,x,width in zip(audit["holdout"],("ratio","share"),(ratio,share),(.003,.05)):
            a,b = held[key]
            assert a<=x<=b
            ok &= b-a<=width
        successes += ok
        counts = dict(spectrometer=case["spectrometer"],guard=case["guard"],same_distribution=True,
                      main_risk=.02,guard_risk=.01)
        corrupt = deepcopy(options)
        corrupt["alignment"]["readings"][-1]["share"] = [.02,.03]
        bad = compare(**counts,**corrupt)
        assert bad["status"]=="holdout_mismatch" and bad["joint_weights"] is None
        assert bad["holdout"]==audit["holdout"] and bad["fit_vertices"]==audit["fit_vertices"]
        exact = compare(**counts)
        print("Exact axis control",exact["status"],exact.get("holdout"),flush=True)
    print("All targets",successes,"/ 2")
    assert successes==2
