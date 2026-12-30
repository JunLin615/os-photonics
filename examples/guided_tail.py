"""Analytic truncation budgets for two rectangular readouts."""
import numpy as np
from os_photonics.guided_patch import guided_patch
from guided_patch import problem, A, B, F0, FULL


def channel(probe, hz, n):
    result = guided_patch(**problem(hz, n, probe, tail=True))
    fields = ("heat", "force", "joint")
    if result["tail_m"] is None:
        raise ValueError("unresolved omitted spectrum")
    return (np.array([result[k] for k in fields]),
            np.array([result["tail_m"][k] for k in fields]))


def differential(hz, n):
    a, ta = channel(A, hz, n)
    b, tb = channel(B, hz, n)
    return b-a, ta+tb


def study(hz):
    reference, remainder = differential(hz, 384)
    for n in (8, 16, 32, 64, 128, 256, 384):
        value, bound = differential(hz, n)
        assert (abs(value-reference) <= bound+remainder+1e-24).all()
        scale = np.maximum(0., abs(value)-bound)
        passed = bound <= .01*scale+1e-22
        print(hz, n, "upper m", bound, "lower m", scale, passed)
        yield passed


def control():
    assert guided_patch(**problem(3*F0, 0, A, tail=True))["tail_m"] is None
    assert not any(guided_patch(**problem(3*F0, 0, FULL, tail=True))["tail_m"].values())
    for n in (0, 1, 4, 16):
        x = guided_patch(**problem(0., n, A, orders=[n, 2*n], tail=True))
        y = guided_patch(**problem(0., 128, A, tail=True))
        for k in ("heat", "force", "joint"):
            assert abs(x[k]-y[k]) <= x["tail_m"][k]+y["tail_m"][k]+1e-24


if __name__ == "__main__":
    control()
    passed = np.array([list(study(r*F0)) for r in (0., .985, 1.015, 1.71, 2.24, 3.07)])
    print("counts", passed.sum(axis=0), passed.all(axis=2).sum(axis=0))
