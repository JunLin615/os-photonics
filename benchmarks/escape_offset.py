"""Common slit displacement, discrete spectrum. #7 8236775266."""
import json
from functools import lru_cache
import numpy as np
from escape_slit import LINES, spectrum, metrics
from os_photonics.slit_flux import correlations, integrate, offset_model


def search(data, width):
    # Nonnegative line powers, pump margin, signal margin. Require
    # positive signal to use the linearized share condition.
    rates = np.array([w*eta for w, _, _, _, eta in LINES])
    matrix = np.vstack((np.eye(3), rates*[-.92, .08, .08], [0, .5, .5]))
    models = [offset_model(freq=f, weights=c, width_nm=width) for f, c in data]
    curvature = abs(matrix)@np.array([q for _, q in models])

    @lru_cache(None)
    def margins(distance):
        powers = np.array([[g(sign*distance) for g, _ in models] for sign in (-1, 1)])
        return powers@matrix.T-[0, 0, 0, 0, .70]

    def first(a, b):
        lower = np.minimum(margins(a), margins(b))-curvature*(b-a)**2/8
        if np.all(lower >= 0):
            return None
        if b-a <= 1:
            return a, b
        mid = (a+b)/2
        return first(a, mid) or first(mid, b)

    if margins(0).min() < 0:
        return dict(status="outside_at_center", center=metrics(margins(0)[0, :3].tolist()))
    bracket = first(0., 5000.)
    if bracket is None:
        return dict(status="within", radius_nm=5000.)
    a, b = bracket
    index = int(np.argmin(margins(b).min(axis=1)))
    return dict(status="bracket" if margins(b).min() < 0 else "unresolved",
                safe_nm=a, probe_nm=(-b, b)[index], calls=margins.cache_info().currsize,
                probe=metrics(margins(b)[index, :3].tolist()))


def study():
    for n in (16384, 32768):
        data, raw = [], []
        for line in LINES:
            v, dv, f, _ = spectrum(line, 500000, 5000, n)
            raw.append((line[0], v, f))
            data.append(correlations(wavelength_nm=line[0], dv=dv, amplitudes=f))
        for width in (30000, 28000, 32000):
            row = search(data, width)
            if row["status"] == "bracket":
                direct = [integrate(wavelength_nm=w, v=v, amplitudes=f, width_nm=width,
                                    center_nm=row["probe_nm"], order=64) for w, v, f in raw]
                row["direct"] = metrics(direct)
                assert max(abs(a-b) for a, b in zip(direct, row["probe"]["T"])) < 1e-10
                assert row["direct"]["signal"] < .70
            yield dict(n=n, width_nm=width, **row)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
