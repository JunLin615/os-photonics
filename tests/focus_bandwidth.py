"""Independent differential-equation check including filter memory across shutters."""
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from os_photonics.focus_volume import detect
from os_photonics.focus_feedback import run

sample = runpy.run_path(str(Path(__file__).with_name("focus_readout.py")))
electronics = dict(bandwidth_Hz=85e6,responsivity_A_W=.7,initial_IQ_A=[1e-5,-2e-5],
                   mixer=dict(reference_Hz=250e6,phase_rad=.21))
read = dict(sample["read"],electronics=electronics,gates_s=[[6e-9,8e-9],[1e-9,7e-9],[0,2e-9]])
out = run(**dict(sample["data"],readouts=[read]))
record = out["readouts"][0]
assert record==detect(json.loads(json.dumps(out,allow_nan=False)),**read)
# Integrate in ns with currents in A, accumulating A ns. Drive from port powers.
state = np.array([1e-5,-2e-5,0.,0.,0.,0.])
clock = {0:state}
for row,(begin,end) in zip(out["intervals"],[(0,2),(2,6),(6,8)]):
    signal = complex(*row["endpoint"]["receiver_sqrt_W"][0][0])

    def ode(t,y):
        lo = (.01+.02j)*np.exp(-.5j*np.pi*t)*np.array([1,-1j])
        current = .35*(abs(signal+lo)**2-abs(signal-lo)**2)
        phase = .5*np.pi*t+.21
        return np.r_[2*np.pi*.085*(current-y[:2]),y[:2],2*y[0]*np.cos(phase),2*y[0]*np.sin(phase)]

    trace = solve_ivp(ode,[begin,end],state,rtol=1e-10,atol=1e-15,t_eval=range(begin+1,end+1))
    clock.update(zip(trace.t,trace.y.T))
    state = trace.y[:,-1]
for gate,(a,b) in zip(record["gates"],[(6,8),(1,7),(0,2)]):
    np.testing.assert_allclose(gate["end_IQ_A"],clock[b][:2],atol=1e-14,rtol=1e-9)
    np.testing.assert_allclose(gate["integrated_IQ_C"],(clock[b]-clock[a])[2:4]*1e-9,
                               atol=1e-23,rtol=1e-9)
    np.testing.assert_allclose(gate["demodulated_XY_A"],(clock[b]-clock[a])[4:]/(b-a),
                               atol=1e-14,rtol=1e-9)
dark = record["gates"][0]
assert dark["difference_J"]==0 and abs(dark["end_IQ_A"][0])>1e-9
print(dark)
dc = detect(out,**dict(read,detuning_Hz=0,electronics=dict(electronics,initial_IQ_A=[0,0])))
gate = dc["gates"][2]
expected = gate["difference_J"]*.7/2e-9*(1-np.exp(-2*np.pi*85e6*2e-9))
assert abs(expected-gate["end_IQ_A"][0])<1e-16
# With no RF rotation the in-phase result is twice the mean physical current.
zero = dict(electronics,mixer=dict(reference_Hz=0,phase_rad=0))
for gate in detect(out,**dict(read,electronics=zero))["gates"]:
    x,y = gate["demodulated_XY_A"]
    assert abs(x-2*gate["integrated_IQ_C"][0]/(gate["end_s"]-gate["start_s"]))<1e-16
    assert y==0
# Altering the alternative optical phase's initial current cannot affect the mixer.
other = dict(electronics,initial_IQ_A=[1e-5,.05])
for orig,alt in zip(record["gates"],detect(out,**dict(read,electronics=other))["gates"]):
    assert orig["demodulated_XY_A"]==alt["demodulated_XY_A"]
