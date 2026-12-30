"""Jensen and edge bounds for one cosine moment."""
import numpy as np
from os_photonics.guided_envelope import load_bounds


def check():
    args = dict(size_m=[1., 1.], xy_m=[[0., 0.], [.5, 0.], [0., .5]], triangles=[[0, 1, 2]],
                modes=[(1, 0), (0, 0)], response_m_W=[[1., 0.], [0., 3.]])
    for n in (3, 8, 16):
        row, flat = load_bounds(**args, power_W=[.5, .5, 0.], divisions=n)
        a, b = row["interval_m"]
        assert a <= .5 and b >= 1/np.sqrt(2)
        np.testing.assert_allclose(flat["interval_m"], [3., 3.])
        np.testing.assert_allclose(row["minimum"]["value_m"], .5)
        if n % 2 == 0:
            np.testing.assert_allclose(row["maximum"]["value_m"], 1/np.sqrt(2))
        for key in ("minimum", "maximum"):
            x, y = row[key]["xy_m"].T
            p = row[key]["power_W"]
            np.testing.assert_allclose([p.sum(), p @ x, p @ y], [1., .25, 0.])
            np.testing.assert_allclose(p @ np.cos(np.pi*x), row[key]["value_m"])
    lone = load_bounds(**args, power_W=[1., 0., 0.], divisions=8)[0]
    np.testing.assert_allclose(lone["minimum"]["xy_m"], [[0., 0.]])


if __name__ == "__main__":
    check()
