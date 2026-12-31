"""Compare separate RC stages to time integration of actual port powers."""
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp
from os_photonics.focus_volume import detect

sample = runpy.run_path(str(Path(__file__).with_name("focus_imbalance.py")))
spec,result,e = (sample[k] for k in ("spec","result","e"))
arms = [dict(bandwidth_Hz=.5e6,responsivity_A_W=.86,dark_A=1e-6),
        dict(bandwidth_Hz=1.4e6,responsivity_A_W=.63,dark_A=2e-6,initial_IQ_A=[4e-6,1e-6])]
dual = dict(arms=arms,mixer=e["mixer"])
gates = detect(result,**spec,electronics=dual)["gates"]
for j,sign in enumerate([1,-1]):
    state = np.zeros(6)
    state[:2] = arms[j].get("initial_IQ_A",0)
    ticks = {}
    for left,right,field in [(0,1,.003+.001j),(1,4,0.)]:
        def rhs(t,y):
            ref = .01*np.exp(.8j*np.pi*t)*np.array([1,-1j])
            current = arms[j]["responsivity_A_W"]*.5*abs(field+sign*ref)**2+arms[j]["dark_A"]
            phase = 1.26*np.pi*t-.2
            return np.r_[2*np.pi*[.5,1.4][j]*(current-y[:2]),y[:2],
                         2*y[0]*np.cos(phase),2*y[0]*np.sin(phase)]
        path = solve_ivp(rhs,[left,right],state,atol=1e-16,rtol=1e-11,dense_output=True)
        state = path.y[:,-1]
        for t in (.3,1,3.1,4):
            if left<=t<=right:
                ticks[t] = path.sol(t)
    for g,(a,b) in zip(gates,[(.3,3.1),(1,4)]):
        diff = ticks[b]-ticks[a]
        arm = g["arms"][j]
        np.testing.assert_allclose(arm["end_IQ_A"],ticks[b][:2],atol=1e-14)
        np.testing.assert_allclose(arm["integrated_IQ_C"],diff[2:4]*1e-6,atol=1e-20)
        np.testing.assert_allclose(arm["demodulated_XY_A"],diff[4:]/(b-a),atol=1e-14)
print(gates[0]["demodulated_XY_A"])
arms[1].update(bandwidth_Hz=.5e6,initial_IQ_A=[0,0])
for g,h in zip(detect(result,**spec,electronics=dual)["gates"],sample["gates"]):
    for key in ("end_IQ_A","integrated_IQ_C","demodulated_XY_A"):
        np.testing.assert_allclose(g[key],h[key],rtol=1e-11)
