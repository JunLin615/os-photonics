from os_photonics.angular_cutoff import bound

case = dict(wavelength_nm=532, waist_nm=5000, width_nm=32000, u=.7)
rows = [bound(**case, sigma=n) for n in (4, 6, 8, 10, 50)]
assert rows[-1]["flux_error"] == 0
for a, b in zip(rows, rows[1:]):
    assert a["flux_error"] > b["flux_error"]
    assert a["omitted_upper"] > b["omitted_upper"]
assert rows[0]["omitted_upper"] < .000064 < rows[0]["flux_error"]
assert bound(**dict(case, u=-.7), sigma=6) == rows[1]
