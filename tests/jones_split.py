"""Degenerate, crossing and coupled arm optima."""
import numpy as np
from os_photonics.jones_split import extrema

for p in (0, .01, .25, .5, .75, .999, 1):
    for a, b, c in ((1, 1, 0), (3, -2, 0), (1, 4, 2j), (-3, -1, 2-1j), (0, 0, 0)):
        matrix = np.kron([[a, c], [np.conj(c), b]], np.eye(2))
        out = extrema(matrix=matrix, squared_norm=2, forward_fraction=p)
        for key, sign in (("minimum", -1), ("maximum", 1)):
            target = 2*(p*a+(1-p)*b+sign*2*abs(c)*np.sqrt(p*(1-p)))
            v = out[key]["input_xy"]
            assert abs(np.linalg.norm(v[:2])**2-2*p) < 1e-12
            assert abs(np.linalg.norm(v[2:])**2-2*(1-p)) < 1e-12
            assert abs(out[key]["outer"]-target) < 1e-12
            assert abs(out[key]["achieved"]-target) < 1e-12
