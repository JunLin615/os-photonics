"""Existence of matching nine-gate readings, #7 8238238728."""
from fractions import Fraction as F
import json
import numpy as np
from os_photonics.cooling_points import track
from os_photonics.memory_pair import solve
from os_photonics.utilities import guide


def study():
    case = guide("cooling_points")["example"]
    case.pop("source")
    start = 4e-9
    ends = np.array([4,6,9,13,17,24,32,48,72])*1e-9
    case.update(activation_s=start,gates=np.column_stack((ends,np.zeros_like(ends))))
    for ns in (.5,1.7,5.,50.):
        times = np.array([1.,1.11])*ns*1e-9
        raw = [track(**case,tau_s=t,initial_K=[0.,0.]) for t in times]
        fitted = []
        for j in range(2):
            row = solve(histories_K=[r["rise_K"][:,j] for r in raw],
                        retention=[np.exp(-(ends-start)/t) for t in times],
                        pads_K=[r["tail_K"][:,j]+1e-18 for r in raw],
                        gain=[.8,1.2],initial_K=[0.,100e-9])
            fitted.append(row)
        signals, errors = [], []
        for i,t in enumerate(times):
            params = [r["witness"][i] for r in fitted]
            def field(name):
                return np.array([float(F(p[name])) for p in params])
            check = track(**dict(case,order=40),tau_s=t,initial_K=field("initial_K"))
            signals.append(check["rise_K"]*field("gain")+field("dark_K"))
            errors.append(check["tail_K"]*field("gain")+1e-18)
        center = (signals[0]+signals[1])/2
        upper = max(float(np.max(abs(y-center)+pad)) for y,pad in zip(signals,errors))
        lower = max(float(F(r["half_width_K"][0])) for r in fitted)
        assert lower <= upper
        def grade(e):
            return "same" if upper<=e else "excluded" if lower>e else "unresolved"
        yield dict(ns=ns, lower_K=lower, witness_K=upper, pK=grade(1e-12), nK=grade(1e-9),
                   center_K=center.tolist(),receivers=fitted)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
