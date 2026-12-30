"""Nondispersive scaling, enclosure endpoints and independent point solver."""
from flint import arb, ctx
from os_photonics.radial_band import force_band
from os_photonics.radial_enclosure import enclose

case = dict(radius_nm="142.08", wavelength_nm=532, core=("1.50053125", ".01"),
            edge=("1.49953125", ".01"), counter=(0, 1), irradiance_W_m2=1000,
            order=9, steps=16, degree=56, bits=192)
interval = dict(radius_half_nm=".00005", wavelength_half_nm=".0005",
                disk_nm=".01", count=6)
with ctx.workprec(192):
    bound = force_band(**case, **interval)
    assert bound["force_N"] > 0 and bound["interpolation_N"] < arb("1e-28")
    for r, w in (("142.07995", "532.0005"), ("142.08", "532"), ("142.08005", "531.9995")):
        point = enclose(**dict(case, radius_nm=r, wavelength_nm=w))
        assert bound["force_N"].contains(point["force_N"])
    # Simultaneously doubling radius and wavelength preserves kR.
    zero = dict(interval, radius_half_nm=0, wavelength_half_nm=0, count=2)
    original = force_band(**case, **zero)
    doubled = force_band(**dict(case, radius_nm="284.16", wavelength_nm=1064), **zero)
    assert (4*original["force_N"]).overlaps(doubled["force_N"])
    for bad in (dict(count=1), dict(radius_half_nm=-1), dict(wavelength_half_nm=532),
                dict(disk_nm=".000001")):
        try:
            force_band(**case, **dict(interval, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)

with ctx.workprec(192):
    # Check two unequal off-center lines with a known centroid.
    study = dict(interval, radius_half_nm=0, wavelength_half_nm=".001",
                 centroid_half_nm=".0005")
    result = force_band(**case, **study)
    left, right = [enclose(**dict(case, wavelength_nm=w))["force_N"]
                   for w in ("531.999", "532.001")]
    assert result["centered_N"].contains((left+right)/2)
    assert result["centroid_N"].contains((3*left+right)/4)
    assert result["centroid_N"].contains((left+3*right)/4)
    assert result["centered_N"].rad() < result["centroid_N"].rad() < result["force_N"].rad()
    for bad in (dict(centroid_half_nm=-1), dict(radius_half_nm=".0001"),
                dict(wavelength_half_nm=0)):
        try:
            force_band(**case, **dict(study, **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
