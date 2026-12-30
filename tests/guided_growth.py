"""Real sign witnesses, complex pair and non-normal counterexamples."""
import numpy as np
from os_photonics.guided_growth import growth


def check():
    settings = dict(error=.01, margin=.0001, bracket=(1.1, 1.3))
    positive = growth(np.diag([.5, 1.2]), **settings)
    assert positive["status"] == "growth" and positive["sign_change"]
    assert growth(.5*np.eye(2), **settings)["status"] == "contraction"
    pair = growth([[0., 1.2], [-1.2, 0.]], **settings)
    assert pair["status"] == "unresolved" and not pair["sign_change"]
    # Similar to the first diagonal matrix, but an allowed perturbation
    # can move both eigenvalues inside the unit circle.
    matrix = np.array([[.5, 1000.], [0., 1.2]])
    fragile = growth(matrix, **settings)
    assert fragile["status"] == "unresolved" and not fragile["sign_change"]
    matrix[1, 0] = -.00012
    assert max(abs(np.linalg.eigvals(matrix))) < 1.
    for bad in (np.eye(2, dtype=complex), np.zeros((2, 3)), [[float("inf")]]):
        try:
            growth(bad, **settings)
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    check()
