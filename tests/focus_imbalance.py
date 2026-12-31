"""Asymmetric photocurrents including LO common mode and a dark offset."""
from os_photonics.focus_volume import detect
from scipy.integrate import solve_ivp
import numpy as np

def step(t,z):
    return dict(end_s=t*1e-6,endpoint=dict(receiver_sqrt_W=[[[z.real,z.imag]]]))

result = dict(status="computed",intervals=[step(1,.003+.001j),step(4,0.)])
spec = dict(source="synthetic",line=0,receiver=0,local_sqrt_W=[.01,0],
            detuning_Hz=-.4e6,gates_s=[[.3e-6,3.1e-6],[1e-6,4e-6]])
e = dict(bandwidth_Hz=.5e6,responsivity_A_W=[.86,.63],dark_difference_A=-1e-6,
         mixer=dict(reference_Hz=.63e6,phase_rad=-.2))
gates = detect(result,**spec,electronics=e)["gates"]
y = np.zeros(6)
samples = {}
for start,end,s in [(0,1,.003+.001j),(1,4,0.)]:
    def f(t,y):
        ref = .01*np.exp(.8j*np.pi*t)*np.array([1,-1j])
        drive = .43*abs(s+ref)**2-.315*abs(s-ref)**2-1e-6
        phase = 1.26*np.pi*t-.2
        return np.r_[np.pi*(drive-y[:2]),y[:2],2*y[0]*np.cos(phase),2*y[0]*np.sin(phase)]
    trace = solve_ivp(f,[start,end],y,atol=1e-16,rtol=1e-11,dense_output=True)
    y = trace.y[:,-1]
    for t in (.3,1,3.1,4):
        if start<=t<=end:
            samples[t] = trace.sol(t)

for g,(a,b) in zip(gates,[(.3,3.1),(1,4)]):
    diff = samples[b]-samples[a]
    np.testing.assert_allclose(g["end_IQ_A"],samples[b][:2],atol=1e-14,rtol=1e-9)
    np.testing.assert_allclose(g["integrated_IQ_C"],diff[2:4]*1e-6,atol=1e-20,rtol=1e-9)
    np.testing.assert_allclose(g["demodulated_XY_A"],diff[4:]/(b-a),atol=1e-14,rtol=1e-9)
print(gates[-1])
assert gates[-1]["difference_J"]==0
assert abs(gates[-1]["end_IQ_A"][0]-10.5e-6)<5e-9
