"""Strip source grids with a smooth Fourier temperature center."""
import numpy as np
from os_photonics.guided_lateral import lateral_cycle
from guided_feedback import case


def setup(ratio, strips, degree):
    spec = case(8, .2)
    u = np.linspace(-1., 1., strips+1)
    x = (1.+np.sign(u)*abs(u)**degree)/2
    dc = .2*np.diff(x)*np.where(x[:-1] < .5, 1.5, .5)
    return dict(**{k: v for k, v in spec.items() if k not in ("incident_W", "steps", "tolerance_K")},
                edges=x, incident_W=dc, peak_W=.2*dc, length_m=1e-4, frequency_Hz=ratio*1e3**.5/4e-4)


def run(spec, modes):
    row = lateral_cycle(**spec, modes=modes, order=12, phases=64, steps=200, tolerance_K=1e-10)
    if row["status"] != "computed":
        raise RuntimeError(row)
    return row


def sample(coeff, x):
    t = coeff @ np.cos(np.outer(np.pi*np.arange(coeff.shape[2]), x))
    return np.fft.irfft(t, n=128, axis=0, norm="forward")


if __name__ == "__main__":
    for ratio in (.1, .5):
        ref = setup(ratio, 128, 3)
        cases = [setup(ratio, n, d) for n in (16, 64) for d in (1, 2, 3)]
        points = np.unique(np.concatenate([np.linspace(0., 1., 2049)]+[s["edges"] for s in [ref]+cases]))
        target = sample(run(ref, 2048)["cosine_K"], points)
        for spec in cases:
            row = run(spec, 1024)
            dt = abs(sample(row["cosine_K"], points)-target)
            print(ratio, len(spec["peak_W"]), spec["edges"][1], dt.max(),
                  points[np.unravel_index(dt.argmax(), dt.shape)[2]])
