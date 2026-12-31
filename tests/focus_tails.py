"""Independent hidden narrow line and calibration extremum in a gated diode."""
from math import pi
import numpy as np
from os_photonics.focus_noise import spectral_rin

T = 3e-6
rate = 2*pi*3e5
arms = [dict(bandwidth_Hz=3e5,responsivity_A_W=g) for g in (3,1)]
total = dict(status="computed",labels=["end_I_A","integrated_I_C"],covariance=[[0,0],[0,0]])
def evaluate(**settings):
    return spectral_rin(total,[(0,T,1)],[dict(start_s=0,end_s=T)],0,0,arms,None,
        source="synthetic",kind="synthetic",frequency_Hz=[1e4,1e5],minus_delay_s=0,nodes=12,**settings)
variance = 2e-9
nom = evaluate(psd_Hz_inv=[1e-13,2e-13],psd_error_Hz_inv=[2e-14,3e-14],outside_variance_max=variance)
print(np.diag(nom["covariance"]),np.diag(nom["covariance_max"]))
for f in (3e3,1.2e5,3e6):
    w = 2j*pi*f
    # Filtered modulation from zero initial state, plus its integral.
    h = rate/(rate+w)*np.array([np.exp(w*T)-np.exp(-rate*T),
        np.expm1(w*T)/w+np.expm1(-rate*T)/rate])
    for s in (-1,1):
        for t in (-1,1):
            real = evaluate(psd_Hz_inv=[1e-13+s*2e-14,2e-13+t*3e-14])
            cov = real["covariance"]+variance*np.outer(h,h.conj()).real
            assert np.all(nom["covariance_min"]<=cov) and np.all(cov<=nom["covariance_max"])
missing = evaluate(psd_Hz_inv=[1,1],psd_error_Hz_inv=[0,0])
assert missing["rin_outside_radius"] is None and "covariance_max" not in missing
