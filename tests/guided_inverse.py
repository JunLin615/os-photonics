"""Sideband conjugation, conditioning and consistency checks."""
import numpy as np
from os_photonics.guided_inverse import separate_sidebands


def run(rows):
    return separate_sidebands(source="synthetic test", rows=rows)


def row(u, t, y, error=0., sign="positive"):
    return dict(support=u, coating=t, observed=y, sign=sign, observed_error=0.,
                support_error=error, coating_error=error)


def check():
    rows = [row(1, 0, 1j), row(0, 1j, 1, sign="negative")]
    result = run(rows)
    np.testing.assert_allclose(result["center"], [1j, 1j], atol=1e-14)
    assert run(rows[:1])["reason"] == "rank"
    assert run([rows[0]]*2)["reason"] == "rank"
    assert run([dict(r, support_error=1., coating_error=1.) for r in rows])["reason"] == "noncontractive"
    assert run(rows+[row(1, 0, 8)])["status"] == "incompatible"
    nominal = [row(1, 0, 1., .05), row(0, 1., 2., .05)]
    bounded = run(nominal)
    corner = np.linalg.solve(np.eye(2)-.05*np.ones((2, 2)), [1., 2.])
    np.testing.assert_allclose(corner-bounded["center"], bounded["radius"], rtol=1e-12)


if __name__ == "__main__":
    check()
