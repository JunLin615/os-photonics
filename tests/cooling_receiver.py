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

# The single retained (0,0,0) mode has exponential decay.
one = response(**dict(args, order=1), time_s=t, clock_radius=.05)
u = theta*(np.pi/2)**2
np.testing.assert_allclose(one["clock_slope_K_W"], -u*one["response_K_W"], rtol=1e-13)
np.testing.assert_allclose(one["clock_quadratic_K_W"],
                           u*u*np.exp(.05*u)*one["response_K_W"]/2, rtol=1e-13)
for drift in (-.05, -.01, .03, .05):
    expected = np.array([images(theta*(1+drift), .3, .55, *r[2])/length for r in receivers/length])
    full = response(**args, time_s=t, clock_radius=.05)
    model = full["response_K_W"]+drift*full["clock_slope_K_W"]
    bound = drift**2*full["clock_quadratic_K_W"]+full["clock_tail_K_W"]
    assert np.all(abs(model[:, 0]-expected) <= bound[:, 0])
for bad_radius in (-1., 1., np.nan):
    with np.testing.assert_raises(ValueError):
        response(**args, time_s=t, clock_radius=bad_radius)

# Integrate the Gaussian images over time separately.
nodes, weights = np.polynomial.legendre.leggauss(16)
errors = []
for delay in (.004, .012, .032):
    for width in (.001, .008, .024):
        readings = response(**args, time_s=delay*1e6*length**2, duration_s=width*1e6*length**2)
        for rec, result in zip(receivers/length, readings["response_K_W"][:, 0]):
            expected = sum(w*images(delay+(1+x)*width/2, .3, .55, *rec[2])
                           for x, w in zip(nodes, weights))/(2*length)
            errors.append(abs(result-expected))
            assert errors[-1] <= max(1e-7, 1e-8*abs(expected))
print("Exposure image difference K/W", max(errors))
with np.testing.assert_raises(ValueError):
    response(**args, time_s=t, duration_s=-1.)
