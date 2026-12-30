"""Independent local oscillator and one imperfect odd-mode analyzer."""
import numpy as np
from os_photonics.guided_fringe import guided_homodyne
from os_photonics.guided_gates import gate_means
from os_photonics.count_limits import _mean_interval
from guided_counts import RATIOS, WINDOWS, OFFSET
from guided_fringe import arm, F0


C = .0006+.0005j
LO = .01j
K = 2*np.pi/633e-9


def gates(ratio, order=256, size=16):
    a = arm(ratio*F0, order, size, 0)
    a["static_m"] = .001*a["static_m"]
    a["modulation_m"] = .001*a["modulation_m"]
    local_x = np.tile(np.polynomial.legendre.leggauss(size)[0], size)
    mode = C.conjugate()+np.sqrt(3*(1-abs(C)**2))*local_x
    result = guided_homodyne(arm=a, analyzer=mode, local_field=LO, wavelength_nm=633., sidebands=12)
    g = gate_means(fringe=result, port="bright", windows=WINDOWS, offset=OFFSET)
    assert g["absolute_tail"] <= 1e-14
    t, w = np.polynomial.legendre.leggauss(64)
    times = ((t+1)/16+np.arange(8)[:, None]/8+OFFSET).ravel()
    d = a["static_m"][:, None]+np.outer(a["modulation_m"], np.exp(2j*np.pi*times)).real
    field = (a["weights"]*mode.conj()) @ np.exp(1j*K*d)
    direct = (abs(field+LO)**2/2).reshape(8, -1) @ (w/2)
    np.testing.assert_allclose(direct, g["fraction"], atol=1e-14, rtol=0.)
    return np.array(g["fraction"])


def prepare(ratio):
    means = gates(ratio)
    delta = max(abs(means-other).max() for other in (gates(ratio, size=24), gates(ratio, order=128)))
    uniform = arm(ratio*F0, 256, 0, 0)
    phase = K*.001*abs(uniform["modulation_m"][0])
    check = arm(ratio*F0, 128, 0, 0)
    assert K*.001*abs(uniform["modulation_m"][0]-check["modulation_m"][0]) <= 1e-7
    return means, delta, 2*abs(LO)*.001*min(1., phase+1e-7)


def study():
    rng = np.random.Generator(np.random.PCG64(41150))
    settings = {r: prepare(r) for r in RATIOS}
    threshold = np.log(2*288/.05)
    for scale in (1e10, 1e12, 1e14):
        for r, (means, delta, variation) in settings.items():
            counts = np.array([rng.poisson([scale*v+10, 40]) for v in means])
            on, off = [np.array([_mean_interval(int(v), threshold) for v in col])
                       for col in counts.T]
            truth = np.column_stack((scale*means+10, np.full(8, 40)))
            observed = np.stack([on, off], axis=1)
            covered = ((truth >= observed[:, :, 0]) & (truth <= observed[:, :, 1])).all()
            span = max(0., max(on[:, 0])-min(on[:, 1]))
            bound = 1.01*scale*variation
            print(scale, r, "spatial change", delta, "covered", covered,
                  "min swing", span, "uniform max", bound, "exclude",
                  bool(span > bound) if delta <= 2e-10 else "unresolved")


if __name__ == "__main__":
    study()
