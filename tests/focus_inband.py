"""Independent integration of a zero-state first order gate at uncertain PSD corners."""
import numpy as np
from scipy.integrate import quad_vec
from os_photonics.focus_noise import spectral_rin

T = 2e-6
total = dict(status="computed",labels=["end_I_A","integrated_I_C"],covariance=[[0,0],[0,0]])
arms = [dict(bandwidth_Hz=1e6,responsivity_A_W=g) for g in (3,1)]
def run(nodes):
    return spectral_rin(total,[(0,T,1)],[dict(start_s=0,end_s=T)],0,0,arms,None,
        source="synthetic",kind="synthetic",frequency_Hz=[0,1e6],minus_delay_s=0,nodes=nodes,
        psd_Hz_inv=[2e-12,3e-12],psd_error_Hz_inv=[1e-13,2e-13],outside_variance_max=0)
def kernel(u):
    z = 2j*np.pi*u
    k = 2*np.pi
    h = k/(k+z)*np.array([np.exp(2*z)-np.exp(-2*k),
        1e-6*(np.expm1(2*z)/z+np.expm1(-2*k)/k)])
    return np.outer(h,h.conj()).real
for n in (1,4,8):
    r = run(n)
    print(n,r["rin_quadrature_radius"][0][0])
    for a in [-1,1]:
        for b in [-1,1]:
            ref = quad_vec(lambda u: kernel(u)*((2+.1*a)*(1-u)+(3+.2*b)*u)*1e-6,0,1)[0]
            assert np.all(ref>=r["covariance_min"]) and np.all(ref<=r["covariance_max"])
assert run(8)["rin_quadrature_radius"][0][0]<1e-12
