"""Independent impulse and frequency quadrature of a delayed shared fluctuation."""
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
spectrum = dict(source="test",kind="synthetic",frequency_Hz=[0,4e5,1.7e6],
                psd_Hz_inv=[1e-13,4e-13,0],minus_delay_s=.21e-6,nodes=16)
dual.update(shared_rin_spectrum=spectrum,cross_gate_noise=True)
out = detect(result,**spec,electronics=dual)
joint = out["joint_noise"]
scale = np.tile([1,1e6,1,1],2)
nodes,weights = np.polynomial.legendre.leggauss(48)
def quad(a,b):
    return (a+b)/2+(b-a)*nodes/2,weights*(b-a)/2

times,impulses = [],[]
for l,h in [(0,.3),(.3,1),(1,3.1),(3.1,4)]:
    for t,weight in zip(*quad(l,h)):
        signal = .003+.001j if t<1 else 0
        for sign,rate,gain,delay in [(1,.5,.86,0),(-1,1.4,.63,.21)]:
            response = np.zeros(8)
            rate *= 2*np.pi
            current = .5*gain*abs(signal+sign*.01*np.exp(.8j*np.pi*t))**2
            for i,(a,b) in enumerate([(.3,3.1),(1,4)]):
                if t>=b:
                    continue
                u,v = quad(max(a,t),b)
                pulse = v*rate*np.exp(-rate*(u-t))
                xy = 2*pulse@np.exp(1j*(1.26*np.pi*u-.2))/(b-a)
                response[4*i:4*i+4] = sign*current*np.array([
                    rate*np.exp(-rate*(b-t)),pulse.sum(),xy.real,xy.imag])
            times.append(t-delay)
            impulses.append(weight*response)
expected = np.zeros((8,8))
for a,b in [(0,.4),(.4,1.7)]:
    f,w = quad(a,b)
    density = np.interp(f,[0,.4,1.7],[1,4,0])*1e-7
    H = np.exp(2j*np.pi*np.outer(f,times))@impulses
    expected += (H.conj().T@((density*w)[:,None]*H)).real
matrix = np.asarray(joint["covariance"])
np.testing.assert_allclose(matrix*np.outer(scale,scale),expected,rtol=1e-8,atol=1e-29)
print(np.sqrt(matrix.diagonal()),np.max(abs(joint["rin_quadrature_change"]*np.outer(scale,scale))))
for i,g in enumerate(out["gates"]):
    np.testing.assert_allclose(matrix[4*i:4*i+4,4*i:4*i+4],g["noise"]["covariance"],rtol=1e-9)
arms[1] = dict(arms[0],dark_A=1e-5)
def matched():
    return detect(result,**dict(spec,local_sqrt_W=[0,0]),electronics=dual)["joint_noise"]["shared_rin"]
assert np.any(matched())
spectrum["minus_delay_s"] = 0
assert not np.any(matched())
spectrum["frequency_Hz"] = [0,4e5,4e5]
try:
    matched()
except ValueError:
    pass
else:
    raise AssertionError("duplicate frequency")
