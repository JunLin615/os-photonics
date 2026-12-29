"""Synthetic two-sector cylinder experiment. All net readings in nW."""
import json
from itertools import product

from os_photonics import solve


def predict(candidates):
    # Width in nm maps to nW here because irradiance times length is 1 W/m.
    requests = []
    for radius, gap in candidates:
        for inner, outer in [(0, 1), (1, 1.4)]:
            requests.append(dict(task="subcylinder", wavelength_nm=532,
                                 radius_nm=radius, gap_nm=gap, n=[1.5, .02],
                                 substrate_n=1.5, collection=dict(
                                     inner_na=inner, na=outer, stokes=[1, 0, 1, 0],
                                     irradiance_W_m2=1000, length_y_m=.001)))
    rows = [item["result"]["collection"] for item in solve(requests)]
    for geom, low, high in zip(candidates, rows[::2], rows[1::2]):
        if low["status"] != "computed" or high["status"] != "computed":
            raise ValueError(f"unresolved channel at {geom}")
        intensity, q, _, _ = high["stokes_nm"]
        assert abs(high["power_W"]*1e9 - intensity) < 1e-10
        yield geom, (low["power_W"]*1e9, intensity, (intensity+q)/2, (intensity-q)/2)


def compatible(models, observed, relative, leakage):
    """Eliminate a single common irradiance scale and bounded s leakage."""
    out = []
    for (radius, gap), (low, high, p, s) in models:
        lower, upper = .4, 2.5
        for value, minimum, maximum in zip(observed, (low, high, p),
                                          (low, high, p+leakage*s)):
            assert 0 < minimum <= maximum
            lower = max(lower, value*(1-relative)/maximum)
            upper = min(upper, value*(1+relative)/minimum)
        if lower <= upper:
            out.append(dict(radius_nm=radius, gap_nm=gap,
                            irradiance_W_m2=[1000*lower, 1000*upper]))
    return out


if __name__ == "__main__":
    # Frozen synthetic readings, radius 60 nm and gap 20 nm.
    observed = [26.68857674, 6.59350707, .62226133]
    grid = list(product(range(50, 71, 5), range(0, 41, 10)))
    models = list(predict(grid))
    for channels, leak, count in [(1, 0, 25), (2, 0, 4), (3, 0, 1), (3, .01, 2)]:
        out = compatible(models, observed[:channels], .02, leak)
        assert len(out) == count
        assert any(row["radius_nm"] == 60 and row["gap_nm"] == 20
                   and row["irradiance_W_m2"][0] <= 1000 <= row["irradiance_W_m2"][1]
                   for row in out)
        print(json.dumps(dict(channels=channels, leakage=leak, count=count,
                              candidates=out if channels > 1 else None)))
