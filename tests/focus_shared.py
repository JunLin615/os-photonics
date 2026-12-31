"""Independent impulse quadrature for a single optical noise source and two filters."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics.focus_volume import detect

sample = runpy.run_path(str(Path(__file__).with_name("focus_dual.py")))
spec,result,dual = (sample[k] for k in ("spec","result","dual"))
arms = dual["arms"]
arms[1]["bandwidth_Hz"] = 1.4e6
for arm in arms:
    arm["noise"] = dict(shot=False,white_A_sqrt_Hz=0)
density = 2e-13
dual.update(shared_rin_Hz_inv=density,cross_gate_noise=True)
out = detect(result,**spec,electronics=dual)
matrix = np.array(out["joint_noise"]["shared_rin"])
scale = np.tile([1,1e6,1,1],2)
nodes,weights = np.polynomial.legendre.leggauss(48)
def quad(a,b):
    return (a+b)/2+(b-a)*nodes/2,weights*(b-a)/2
expected = np.zeros((8,8))
for l,h in [(0,.3),(.3,1),(1,3.1),(3.1,4)]:
    for t,weight in zip(*quad(l,h)):
        signal = .003+.001j if t<1 else 0
        response = np.zeros(8)
        for sign,rate,gain in [(1,.5,.86),(-1,1.4,.63)]:
            rate *= 2*np.pi
            current = .5*gain*abs(signal+sign*.01*np.exp(.8j*np.pi*t))**2
            for i,(a,b) in enumerate([(.3,3.1),(1,4)]):
                if t>=b:
                    continue
                u,v = quad(max(a,t),b)
                pulse = v*rate*np.exp(-rate*(u-t))
                xy = 2*pulse@np.exp(1j*(1.26*np.pi*u-.2))/(b-a)
                response[4*i:4*i+4] += sign*current*np.array([
                    rate*np.exp(-rate*(b-t)),pulse.sum(),xy.real,xy.imag])
        expected += weight*1e6*density/2*np.outer(response,response)
np.testing.assert_allclose(matrix*np.outer(scale,scale),expected,rtol=1e-9,atol=1e-29)
for i,g in enumerate(out["gates"]):
    np.testing.assert_allclose(matrix[4*i:4*i+4,4*i:4*i+4],g["noise"]["covariance"],rtol=1e-9)
print(np.sqrt(matrix.diagonal()))
# Same filters and gain, no local oscillator. Dark offsets are not optical.
arms[1] = dict(arms[0],dark_A=1e-5)
balanced = detect(result,**dict(spec,local_sqrt_W=[0,0]),electronics=dual)
assert not np.any(balanced["joint_noise"]["covariance"])
