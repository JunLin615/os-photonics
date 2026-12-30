"""Compare the cooling series to propagation of a known steady profile."""
import numpy as np
from os_photonics.cooling_receiver import response


def images(theta, a, b, c, d):
    # Initial steady profile is mean min(z,s) over s in [a,b].
    # Odd extension through the bath, even through the insulated wall.
    from scipy.special import erf
    x, w = np.polynomial.legendre.leggauss(48)
    value = 0.
    for lo, hi in ((0, a), (a, b), (b, 1)):
        z = (lo+hi+x*(hi-lo))/2
        start = z-(np.maximum(z-a, 0)**2-np.maximum(z-b, 0)**2)/(2*(b-a))
        for j in range(-5, 6):
            for sign in (-1, 1):
                y = sign*z+2*j
                kernel = erf((d-y)/(2*np.sqrt(theta)))-erf((c-y)/(2*np.sqrt(theta)))
                value += (hi-lo)*(-1)**j*sign*(w@(start*kernel))/(4*(d-c))
    return value


length = 568.32e-9
source = np.array([[[0., 1.], [0., 1.], [.3, .55]]])*length
receivers = np.array([[[0., 1.], [0., 1.], z] for z in ([0., .125], [.875, 1.], [.2, .6])])*length
args = dict(length_m=length, conductivity_W_mK=1., capacity_J_m3K=1e6,
            sources_m=source, receivers_m=receivers, order=32)
for theta in (.004, .012, .032):
    t = theta*1e6*length**2
    result = response(**args, time_s=t)
    truth = np.array([images(theta, .3, .55, *r[2])/length for r in receivers/length])
    gap = abs(result["response_K_W"][:, 0]-truth)
    assert np.all(gap <= np.maximum(1e-7, abs(truth)*1e-8))
    rough = response(**dict(args, order=4), time_s=t)
    assert np.all(abs(rough["response_K_W"][:, 0]-truth) <= rough["tail_K_W"][:, 0])
    print(theta, max(gap), max(gap/abs(truth)))
for bad in (dict(time_s=0), dict(capacity_J_m3K=-1), dict(order=0)):
    with np.testing.assert_raises(ValueError):
        response(**{**args, "time_s": t, **bad})
