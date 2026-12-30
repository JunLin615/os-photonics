"""Preselected split of family risk for one four-step receiver and three beam monitors."""
import numpy as np
from os_photonics.utilities import guide
from os_photonics.slit_monitor import solve


def challenge(log_projection=False,new=False):
    rng = np.random.default_rng(9031082 if new else 9031079)
    q = guide("slit_counts")["example"]
    q.update(alpha=.025,calibration=dict(labels=["all"]*4,mean_gain_error=.01,reference_zero_deg=.02))
    rows = guide("slit_direction")["example"]["study"]["readings"]
    w = np.array([complex(*r["weight"]) for r in rows])
    truth = (w@np.array([complex(*r["observed"]) for r in rows])).real/abs(w).sum()
    for N in ((2*10**9,4*10**9,8*10**9) if new else (10**8,10**10,10**12)):
        def frame(scale):
            return [int(rng.poisson(1.2*scale+40)),int(rng.poisson(.9*scale+70))]
        monitor = dict(source="synthetic exchanged beams",alpha=.025/3,
                       independent_log=log_projection,direct=frame(N),swapped=frame(.8*N),
                       dark=[int(rng.poisson(400)),int(rng.poisson(700))],
                       dark_duration_ratio=10,simultaneous=True,common_beam_ratio=True,
                       stable_detectors=True,unsaturated=True,poisson=True)
        for width in ((2e-6,) if log_projection else (2e-6,.001)):
            monitor["power_response"] = [1-width,1+width]
            out = solve(monitor=monitor,receiver=q,alpha=.05)
            lo,hi = out["monitor"]["amplitude_ratio"]
            a,b = out["receiver"]["counts"]["projected"]
            upper = out["receiver"]["conditional_N"][1]
            print(N,width,lo,hi,a<=truth<=b,upper,"passed",lo<=1<=hi and a<=truth<=b and upper< -1e-28)


if __name__=="__main__":
    import sys
    if sys.argv[1:]==["--log"]:
        challenge(True)
        challenge(True,True)
    else:
        challenge()
