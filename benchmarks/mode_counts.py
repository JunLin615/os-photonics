"""Pipe third_mode.py output here. #1110 comment 8227557416."""
import json
import sys
import numpy as np
from os_photonics.mode_counts import compare


def check(row):
    weights = np.polynomial.legendre.leggauss(22)[1]

    def amplitudes(values):
        f = np.asarray(values)@np.array([1, 1j])
        return (np.sqrt(2*np.pi*1e-15*weights)[:, None]*f).ravel()

    field = amplitudes(row["ref_nm"])
    nominal = np.vdot(field, field).real
    for method in ("direct", "reverse", "both"):
        delta = amplitudes(row["rows"][method]["residual_nm"])
        for days in (1, 365):
            result = compare(field=field, difference=delta, wavelength_nm=532,
                             efficiency=1., reference_W=100*nominal, dark_s=0,
                             seconds=days*86400, target_error=.05)
            np.testing.assert_allclose(result["power_W"][1]/nominal-1,
                                       row["rows"][method]["power_relative"], atol=1e-14)
            yield dict(axis=row["axis"], sign=row["sign"], n=row["n"], d=row["d"],
                       days=days, method=method, **result)


if __name__ == "__main__":
    for line in sys.stdin:
        for row in check(json.loads(line)):
            print(json.dumps(row, allow_nan=False))
