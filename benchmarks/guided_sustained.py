"""Check JSONL replay, valid drive limits, and phase reduction of the sustained study."""
import json
import sys
from collections import Counter
import numpy as np


def check(rows):
    assert len(rows) == 70
    keys = set()
    theta = np.linspace(0., 2*np.pi, 2049)
    for r in rows:
        f, n = r["fraction"], r["cells"]
        b, x, y = r["error_W"]
        key = n, f, b, x, y
        assert key not in keys
        keys.add(key)
        error = b+x*np.cos(theta)+y*np.sin(theta)
        assert abs(error).max() <= .005+1e-16
        a = .6*f+x
        phi = np.arctan2(y, a)
        original = .6+.6*f*np.cos(theta)+error
        shifted = .6+b+r["amplitude_W"]*np.cos(theta-phi)
        np.testing.assert_allclose(original, shifted, rtol=0., atol=1e-15)
        if r["status"] == "unique_in_box":
            assert 300 <= r["physical_K"][0] <= r["physical_K"][1] < 320
            assert r["inner_K"] > 1e-5
        else:
            assert r["physical_K"] is None
            if r["status"] == "excluded":
                assert r["outer_K"] < -1e-5
    for n in (512, 2048):
        for f in (.2, .45, .5):
            subset = [r for r in rows if (r["cells"], r["fraction"]) == (n, f)]
            assert Counter(r["group"] for r in subset) == dict(
                dc=11 if f == .45 else 3, harmonic=4, held=2)
            print(n, f, Counter(r["status"] for r in subset))


if __name__ == "__main__":
    check([json.loads(line) for line in sys.stdin])
