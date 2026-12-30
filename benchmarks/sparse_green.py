"""Sparse winding convolution. #1110 comment 8228828010."""
import json
import numpy as np
from os_photonics.winding_green import spectrum
from third_mode import MU, BASE, COARSE, FINE, measure, norm
from counter_winding import model


def trial(pair, weights, selected=False):
    def harmonic(j, weight):
        return lambda r, u: (.003*weight*np.exp(-1j*j*np.deg2rad(17))*(2*r-1)
                             *(r*np.sqrt(1-u*u))**abs(j))

    harmonics = {j: harmonic(j, weight) for j, weight in zip(pair, weights)}
    solutions = []
    width = 3*max(map(abs, pair))
    targets = set(range(1-width, 2+width))-{1} if selected else None
    discrepancy = 0.
    for radial, grid in zip((16, 24), (COARSE, FINE)):
        ref = model(pair, weights, dict(grid, polar=len(MU)))["far_nm"]
        ref = np.fft.fft(ref, axis=1)/grid["azimuth"]
        out = spectrum(**BASE, harmonics=harmonics, order=grid["order"], radial=radial,
                       polar=grid["polar"], degrees=4 if selected else 3, cosines=MU, targets=targets)
        if selected and grid is FINE:
            full = spectrum(**BASE, harmonics=harmonics, order=grid["order"], radial=radial,
                            polar=grid["polar"], degrees=4, cosines=MU)
            for sparse, complete in zip(out["far_terms_nm"], full["far_terms_nm"]):
                assert set(sparse) == targets.intersection(complete)
                for m, field in sparse.items():
                    gap = norm(field-complete[m])
                    if gap > 1e-9*norm(complete[m]):
                        raise ArithmeticError("pruning changed a retained mode")
                    if gap:
                        discrepancy = max(discrepancy, gap/norm(complete[m]))
        solutions.append((ref, out["far_terms_nm"]))
    for m in range(1-width, 2+width):
        if m == 1:
            continue
        low, ref = [s[0][:, m] for s in solutions]
        powers = [2*np.pi*1e-15*norm(v)**2 for v in (low, ref)]
        key = dict(windings=pair, weights=[[v.real, v.imag] for v in weights], m=m, powers_W=powers)
        if selected:
            key["pruning_error"] = discrepancy
        if abs(m) > COARSE["order"] or min(powers) <= 1e-36:
            yield dict(key, status="truncated" if abs(m) > COARSE["order"] else "weak")
            continue
        rows = {}
        for degree in ((1, 3, 4) if selected else (1, 3)):
            a, b = [sum((term.get(m, 0) for term in terms[:degree]), np.zeros_like(ref))
                    for _, terms in solutions]
            shift = max(norm(a-b), norm(low-ref))/norm(ref)
            rows[degree] = measure(b, ref, shift)
        yield dict(key, status="computed", rows=rows)


if __name__ == "__main__":
    import sys
    for pair in ((1, -1), (1, -2), (1, 0), (-1, 0, 1), (-2, 1, 2)):
        options = (((1, .1j), (.5-.5j, 1+.3j), (1.6, .6), (0, 1)) if len(pair) == 2
                   else ((1, .25j, .7), (.5-.5j, 1+.3j, .6)))
        for weights in options:
            for row in trial(pair, weights, "--selected" in sys.argv):
                print(json.dumps(row, allow_nan=False), flush=True)
