"""Average two cubic grid orientations with fixed fourth moments. #1110 comment 8238109131."""
from itertools import permutations, product
import json
import numpy as np
from jones_fourfold_grid import VIEWS, session, BASE, material, reference, central, rotated, score

WEIGHTS = (.2, .8)


def moments():
    """Independent signed cubic orbit check, averaged over permutations with multiplicities."""
    sites = []
    for axis, _, _ in VIEWS:
        z = axis/np.linalg.norm(axis)
        sites.append(np.array([np.array(p)*sign for p in permutations(z)
                               for sign in product((-1, 1), repeat=3)]))
    powers = np.array(list(product(range(5), repeat=3)))
    powers = powers[powers.sum(axis=1) <= 4]
    means = np.mean(np.prod(np.array(sites)[:, :, None, :]**powers, axis=-1), axis=1)
    # Uniform-sphere even moments E[prod(x_i^k_i)] = prod((k_i-1)!!)/(1+sum k_i)!!.
    def odd(n):
        return np.prod(np.arange(1, n+1, 2))
    exact = [0 if any(p % 2) else np.prod([odd(k-1) for k in p])/odd(1+p.sum())
             for p in powers]
    np.testing.assert_allclose(WEIGHTS@means, exact, atol=1e-14, rtol=0)
    return float(WEIGHTS@np.mean(np.array(sites)[:, :, 0]**6, axis=1)-1/7)


def mix(data, weights):
    combined = []
    for pair in zip(*data):
        points = np.vstack([row[0] for row in pair])
        plus, minus = [np.vstack([w*row[k] for w, row in zip(weights, pair)]) for k in (1, 2)]
        combined.append((points, plus, minus))
    return combined


def trial(data, centers, refs, gap):
    yield from score(centers, refs, gap, mix(data, WEIGHTS), views=VIEWS, weights=WEIGHTS,
                     sixth_moment_residual=moments())


if __name__ == "__main__":
    with session() as worker:
        grids = [[rotated(worker, axis, x, period*j/16) for j in range(16)]
                 for axis, x, period in VIEWS]
    for item in trial(grids, central(), *reference(BASE, material, start=1)):
        print(json.dumps(item, allow_nan=False), flush=True)
