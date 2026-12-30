"""Aperture-resolved dark port versus differential mean OPD."""
from functools import lru_cache
import numpy as np
from os_photonics.guided_fringe import guided_fringe
from guided_patch import F0, L, A, B, response


@lru_cache(None)
def sampled(hz, order, size, index):
    rect = (A, B)[index]
    u, w = np.polynomial.legendre.leggauss(size)
    axes = [L*(lo+(hi-lo)*(u+1)/2) for lo, hi in rect]
    xy = np.stack(np.meshgrid(*axes), axis=-1).reshape(-1, 2)
    return np.outer(w, w).ravel()/4, response(hz, order, None, sample_xy_m=xy.tolist())[2]


def arm(hz, order, size, index):
    if size:
        weights, dc = sampled(0., order, size, index)
        ac = sampled(hz, order, size, index)[1]
    else:
        rect = (A, B)[index]
        weights, dc, ac = np.ones(1), response(0., order, rect)[2:3], response(hz, order, rect)[2:3]
    return dict(weights=weights, static_m=60*dc.real, modulation_m=48*ac)


def time_domain(arms):
    t = np.exp(2j*np.pi*np.arange(512)/512)
    def field(a):
        d = a["static_m"][:, None]+np.outer(a["modulation_m"], t).real
        return a["weights"] @ np.exp((2j*np.pi/633e-9)*d)
    a, b = map(field, arms)
    b *= np.exp(2j*np.pi*.13)
    for y in (abs(a-b)**2/4, abs(a+b)**2/4, 1-(abs(a)**2+abs(b)**2)/2):
        values = np.fft.rfft(y)[:4]/len(t)
        values[1:] *= 2
        yield values


def read(hz, order=256, size=16):
    a, b = [arm(hz, order, size, i) for i in (0, 1)]
    result = guided_fringe(arm_a=a, arm_b=b, wavelength_nm=633, bias_turns=.13,
                           sidebands=40, harmonics=3)
    assert result["port_tail"]["peak"] <= 1e-12
    values = np.array([[result[k]["dc"], *result[k]["peak"]] for k in ("dark", "bright", "rejected")])
    np.testing.assert_allclose(values, list(time_domain((a, b))), rtol=0., atol=1e-11)
    np.testing.assert_allclose(values.sum(axis=0), [1, 0, 0, 0], rtol=0., atol=1e-12)
    return values


def study():
    for ratio in (.95, 1.70, 1.75, 2.21, 2.97, 3.03):
        hz = ratio*F0
        spatial = read(hz)
        ref = spatial[0]
        changes = abs(np.stack([read(hz, order=128)[0], read(hz, size=24)[0]])-ref)
        resolved = (changes <= .002*abs(ref)+2e-8).all(axis=0)
        delta = read(hz, size=0)[0]-ref
        passed = resolved & (abs(delta) <= .01*abs(ref)+1e-7)
        print(ratio, "dark", ref, "rejected DC", spatial[2, 0].real, "controls", changes,
              "resolved", resolved, "mean minus spatial", delta, "passed", passed)
        yield [resolved, passed]


if __name__ == "__main__":
    rows = np.array(list(study()))
    print("counts", rows.sum(axis=0), rows.all(axis=2).sum(axis=0))
