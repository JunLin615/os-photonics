"""Continuous-time sufficient test for the two thermal receivers. #7 8238278409."""
import json
import numpy as np
from os_photonics.cooling_points import track, observe
from os_photonics.cooling_clock import prepare
from os_photonics.memory_uniform import bound
from os_photonics.utilities import guide


def setup():
    case = guide("cooling_points")["example"]
    case.pop("source")
    protocol = {k:case.pop(k) for k in ("history","gates","offsets_s")}
    start = 4e-9
    data = prepare(**case)
    rates = data["rates"]
    pulses = sum(g*np.exp(-rates*a)*(-np.expm1(-rates*(b-a))) for a,b,g in protocol["history"])
    age = start+np.array(protocol["offsets_s"])
    amplitude = data["rows"]*pulses*np.exp(-age[:,None]*rates)
    protocol["gates"] = [[start,0.]]
    control = observe(**case,**protocol)
    assert np.max(abs(amplitude.sum(1)-control["rise_K"][0])) < 1e-18
    initial = np.clip(amplitude.sum(1),0.,100e-9)
    ends = np.r_[np.array([4,6,9,13,17,24,32,48,72])*1e-9,np.geomspace(73e-9,5e-6,24)]
    protocol.update(gates=np.column_stack((ends,np.zeros_like(ends))),
                    activation_s=start,initial_K=initial)
    return case,protocol,rates,amplitude,control,initial


def study():
    case,protocol,rates,amplitude,control,initial = setup()
    for ns in (.5,1.7,5.,50.):
        times = np.array([1.,1.11])*ns*1e-9
        estimates = [bound(rates_per_s=rates,amplitudes_K=amplitude[j],
                           tail_K=control["tail_K"][0,j],initial_K=initial[j],
                           gain=.8,tau_s=times) for j in range(2)]
        states = [track(**dict(case,order=40),**protocol,tau_s=t) for t in times]
        gap = abs(states[0]["rise_K"]-states[1]["rise_K"])
        pad = states[0]["tail_K"]+states[1]["tail_K"]+1e-18
        observed = np.max(.4*(gap-pad),axis=0)
        limits = np.array([r["half_width_K"] for r in estimates])+1e-18
        assert np.all(observed<=limits)
        yield dict(ns=ns,initial_K=initial.tolist(),max_sample_lower_K=observed.tolist(),
                   half_width_K=limits.tolist(),pK=bool(max(limits)<=1e-12),
                   nK=bool(max(limits)<=1e-9))


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False),flush=True)
