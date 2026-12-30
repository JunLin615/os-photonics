"""Reachable amplitudes, exact subdivisions and contrast with endpoint-only evidence."""
from math import hypot
import numpy as np
from os_photonics.guided_thermal_report import example
from os_photonics.guided_drive_region import region, _rectangle, _split


def check():
    means, amplitudes = _rectangle(1., .02, [.1, .03, .04])
    assert means == [.9, 1.1] and amplitudes == [0., hypot(.05, .04)]
    for bounds in (means, amplitudes, [.2, .2]):
        pieces = _split(bounds, 7)
        low, high = np.array([(v-r, v+r) for v, r in pieces]).T
        np.testing.assert_allclose([low[0], high[-1]], bounds, rtol=0., atol=1e-15)
        np.testing.assert_allclose(low[1:], high[:-1], rtol=0., atol=1e-15)

    data = dict(example("weighted"), peak_W=.12, drive_errors_W=[.001]*3)
    del data["source"], data["method"]
    single = region(**data, partitions=[0, 0])
    assert single["status"] == "unresolved_region"
    for row in single["corners"]:
        assert row["status"] == "unique_in_box"
        mean, x, y = row["coefficients_W"]
        assert abs(mean-.6) <= .001+1e-15 and abs(x-.12) <= .001+1e-15 and abs(y) <= .001
        assert hypot(x, y) == row["amplitude_W"]
    cover = region(**data, partitions=[1, 1])
    assert cover["status"] == "unique_per_drive" and len(cover["blocks"]) == 1
    with np.testing.assert_raises(ValueError):
        region(**data, partitions=[0, 1])
    with np.testing.assert_raises(ValueError):
        _rectangle(.6, .5, [.1, 0., .1])


if __name__ == "__main__":
    check()
