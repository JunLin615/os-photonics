"""Prescribed rectangular support heat current versus a continuum enclosure."""
from itertools import product
import json
from flint import arb, ctx
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_pulse_admittance import surface


def network(m, p, on):
    width = np.diff((np.arange(m+1)/m)**p)
    links = 50*np.r_[width[:-1]+width[1:], width[-1]]
    edges = np.eye(m)-np.eye(m, k=1)
    matrix = edges.T @ (edges/links[:, None])
    block = np.zeros((m+1, m+1))
    block[0, -1] = 1
    block[:m, :m] = -matrix
    block[:m] /= width[:, None]*1000
    # A single pulse contributes the last column of the affine transfer.
    end = np.linalg.solve(np.eye(m)-expm(block[:m, :m]*50000),
                          expm(block*on)[:m, -1])
    for age in (0, 1, 5, 50000-on):
        center = (expm(block[:m, :m]*age) @ end)[0]
        yield age, center+(50*width[0] if age == 0 else 0.)


if __name__ == "__main__":
    for n, exponent, on in product((32, 64, 128), (1, 2), (10, 50, 100)):
        for age, prediction in network(n, exponent, on):
            for bits in (96, 160):
                bound = surface(resistance_K_W=100, capacity_nJ_K=1000, peak_mW=1000,
                                period_ns=50000, on_ns=on, after_ns=age, bits=bits)
                with ctx.workprec(bits):
                    reference = arb(bound["rise_K"])
                    diff = arb(float(prediction))-reference
                    print(json.dumps(dict(cells=n, grading=exponent, on_ns=on, after_ns=age,
                                          bits=bits, reference=bound, network_K=prediction,
                                          error_K=str(diff), narrow=bool(2*reference.rad() <= arb("1e-6")),
                                          within=bool(abs(diff) <= arb(".01")))))
