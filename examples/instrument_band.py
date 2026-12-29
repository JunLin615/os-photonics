"""Synthetic full-fringe instrument check, independent of film recursion."""
import json
from math import asin, pi
from pathlib import Path
from tempfile import TemporaryDirectory

from os_photonics import solve
from os_photonics.spectra import observations, read_spectrum, rectangular_band

with TemporaryDirectory() as tmp:
    path = Path(tmp)/"ideal.csv"
    # The full-fringe mean of the Airy function is 1/sqrt(1+9/16).
    path.write_text("wavelength,angle_deg,polarization,T,sigma_T\n600,0,s,0.8,0.00001\n")
    table = read_spectrum(path, kind="synthetic", source="analytic fringe average",
                          specimen="film", instrument="uniform wavenumber",
                          wavelength_unit="nm", power_unit="fraction")
    rows = observations(table, split="fit", quantity="T")

thickness = [15000, 15000+asin(2/3)*600/(4*pi)]
designs = [dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)]) for d in thickness]
params = dict(source="synthetic boxcar", coordinate="cm^-1", width=1e7/60000)
for n in [1, 4, 8, 16, 32, 64]:
    data = rows if n == 1 else rectangular_band(rows, bins=n, **params)
    report = solve(dict(task="calibrate", observations=data, candidates=designs, delta_chi2=1))["result"]
    if n == 1:
        assert report["retained"] == [1]
    elif n >= 8:
        assert report["retained"] == [0]
    print(json.dumps(dict(bins=n, best_nm=thickness[report["retained"][0]],
                          chi2=[s["fit_chi2"] for s in report["scores"]])))

assert report["scores"][0]["fit_chi2"] < 1e-14
assert 77 < report["scores"][1]["fit_chi2"] < 79
mixed = rectangular_band(rows, source="ideal", coordinate="nm", width=4, bins=2,
                         angle_width_deg=8, angle_bins=2)[0]
assert [s["angle_deg"] for s in mixed["samples"]] == [-2, 2, -2, 2]
assert [s["wavelength_nm"] for s in mixed["samples"]] == [599, 599, 601, 601]
assert sum(s["weight"] for s in mixed["samples"]) == 1
assert mixed["id"] == rows[0]["id"] and len(rows[0]["samples"]) == 1
for changes in (dict(width=1200), dict(angle_width_deg=180), dict(bins=1)):
    try:
        rectangular_band(rows, **dict(dict(source="test", coordinate="nm", width=4, bins=2,
                                          angle_width_deg=2, angle_bins=2), **changes))
    except ValueError:
        continue
    raise AssertionError("accepted invalid band")
