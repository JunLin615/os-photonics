"""Independent covariance ODE in microseconds for a pair of inhomogeneous Poisson signals."""
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp
from os_photonics.focus_volume import detect

sample = runpy.run_path(str(Path(__file__).with_name("focus_dual.py")))
spec,result,dual = (sample[k] for k in ("spec","result","dual"))
dual["arms"][1]["bandwidth_Hz"] = 1.4e6
for i,arm in enumerate(dual["arms"]):
    arm["noise"] = dict(shot=True,white_A_sqrt_Hz=(i+1)*1e-12)
gates = detect(result,**spec,electronics=dual)["gates"]
for gate,(a,b) in zip(gates,[(.3,3.1),(1,4)]):
    total = np.zeros((4,4))
    scale = np.array([1.,1e6,1.,1.])
    for j,sign in enumerate([1,-1]):
        r = 2*np.pi*[.5,1.4][j]
        for key in ["shot","white"]:
            state = np.zeros(16)
            for left,right in zip([0,a,1],[a,1,b]):
                if left==right:
                    continue
                def ode(t,state):
                    signal = .003+.001j if left<1 else 0
                    power = .5*abs(signal+sign*.01*np.exp(.8j*np.pi*t))**2
                    density = 1.602176634e-19*([.86,.63][j]*power+(j+1)*1e-6)
                    if key=="white":
                        density = .5*((j+1)*1e-12)**2
                    phi = 1.26*np.pi*t-.2
                    vec = np.array([-r,1,2*np.cos(phi)/(b-a),2*np.sin(phi)/(b-a)])
                    if left<a:
                        vec[1:] = 0
                    m = np.outer(vec,state.reshape(4,4)[0])
                    m[0,0] += .5*r*r*density*1e6
                    return (m+m.T).ravel()
                state = solve_ivp(ode,[left,right],state,rtol=1e-11,atol=1e-30).y[:,-1]
            actual = np.array(gate["arms"][j]["noise"][key])*np.outer(scale,scale)
            np.testing.assert_allclose(actual,state.reshape(4,4),rtol=1e-8,atol=1e-26)
            total += actual
    np.testing.assert_allclose(total,np.array(gate["noise"]["covariance"])*np.outer(scale,scale))
    print(np.sqrt(np.diag(total))/scale)
