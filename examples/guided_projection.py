"""Isolate lateral quadrature from thickness and modal truncations."""
from functools import lru_cache

import numpy as np
from os_photonics.guided_projection import projected_return
from guided_volume import fractions, CAP, A, L, LAYER, F0, problem, result


@lru_cache(None)
def values(hz, size, count=32, slices=32, cutoff=128):
    bins = fractions(count)
    cap = dict(CAP, slices=slices, source_fractions=(bins/bins.sum()).tolist())
    patch = problem(hz, cutoff, A, thermal_cap=cap)
    force = patch.pop("force_N")
    patch.pop("heat_W")
    output = projected_return(
        patch=patch, probe_m=patch.pop("probe_m"), quadrature=size, bath_K=300.,
        heat_W=(np.array([.040, .032])*fractions(1).sum()).tolist(), force_N=[.06*force, .048*force],
        coating=dict(wavelength_nm=633., substrate_n=1.52, reference_K=300., valid_K=[290., 310.],
                     layers=[dict(LAYER, thickness_nm=101./slices)]*slices))
    return np.array([[[output[method][sign][key] for key in ("total", "support", "coating")]
                      for sign in ("positive", "negative")] for method in ("raw", "corrected")])


def run():
    for ratio in (1.13, 1.75, 2.61, 3.03, 3.31):
        hz = F0*ratio
        ref = result(hz, 32, 32, 128, 48)
        drift = result(hz, 32, 32, 128, 64)-ref
        ok = abs(drift) <= .0005*abs(ref)+1e-9
        print(ratio, "reference", ref, "drift", drift, "resolved", ok)
        trial = values(hz, 16)
        np.testing.assert_allclose(trial[0], result(hz, 32, 32), atol=1e-16, rtol=1e-12)
        deltas = [*list(values(hz, 8)-ref), *list(trial-ref)]
        for varied in (dict(count=64), dict(slices=64), dict(cutoff=192)):
            deltas.append((values(hz, 16, **varied)-trial)[1])
        print("deltas (8 raw/corrected, 16 raw/corrected, source, readout, lateral)", np.array(deltas),
              flush=True)
        yield ok & (abs(np.array(deltas)) <= .001*abs(ref)+1e-9)


if __name__ == "__main__":
    print("counts", np.array(list(run())).sum(axis=(0, 2)))
