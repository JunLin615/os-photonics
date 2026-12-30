"""Independent propagation checks for the rounded heat envelope."""
from flint import arb, ctx
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_ramp_arb import check
from os_photonics.guided_tail_modes import verified, tail
from os_photonics.guided_thermal_report import example


def run():
    t = example("weighted")["thermal"]
    cap = t["cap"]
    film = np.zeros(65)
    support = np.zeros_like(film)
    scales = []
    for r, a in verified(ctx.prec):
        def samples(layer, width, initial):
            matrix = np.array([[0., -1/layer["conductivity_W_mK"]],
                               [float(r)*layer["capacity_J_m3K"], 0.]])
            return np.array([expm(x*matrix)@initial for x in np.linspace(0., width, 65)])

        profile = samples(cap, cap["thickness_m"], [1., 0.])
        film += float(a)*profile[:, 0]
        front, flow = profile[-1]
        shifted = [front-flow*cap["contact_m2K_W"], flow]
        rear = samples(t, t["height_m"], shifted)
        assert rear[-1, 0] > 0
        support += float(a)*rear[:, 0]
        scales.append((float(a), float(r)))
    assert film.min() > 1.
    assert min(support-np.linspace(100/110, 0., 65)) > 0.
    for dt in ("1e-8", "1e-6", "1e-4"):
        ref = sum(a*np.exp(-r*float(dt)) for a, r in scales)
        assert abs(ref-float(tail(arb(dt)))) < 1e-14
    row = check(64, ".04", 2, refine=True, multiple=True, preheat=True)
    assert row["status"] == "exit"
    assert (arb(row["elapsed_s"])+arb(row["prior_s"])).overlaps(arb(row["total_s"]))
    with np.testing.assert_raises(ValueError):
        check(64, refine=True, multiple=True, preheat=True)


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
