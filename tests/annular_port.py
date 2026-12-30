"""Analytic synthetic angular polynomial, exact full-sphere and hemisphere moments."""
from flint import acb, arb, ctx
from os_photonics.radius_field import annulus

with ctx.workprec(192):
    # S1 = 1 + T2 = 2 mu², S2 = i T1 = i mu.
    row = ([1, 0, 1], [0, acb(0, 1), 0])
    model = dict(bits=192, wavelength_nm=532, order=2, direct=row, disk=row,
                 samples=[row]*2, theta=[arb.pi()/4, 3*arb.pi()/4], factor=0, tail=0)
    scale = (arb.pi()*arb("1e-15")).sqrt()*532/(2*arb.pi())

    def read(receiver, band=(0, 180)):
        return annulus(model=model, band_deg=band, receiver=receiver, irradiance_W_m2=1000)

    out = read([(0, 0), (0, 3j)])
    assert out["enclosure"].contains(acb(0, 1)*scale*(arb(2)/3).sqrt())
    expected = scale*(arb(8)/5+arb(2)/3).sqrt()
    assert abs(out["norm_upper"]-expected) < scale*arb("1e-40")
    assert read([(1, 0)], (0, 90))["enclosure"].contains(acb(0, 1)*scale*2/3)
    assert read([(0, 1)], (90, 180))["enclosure"].contains(scale/2)
    assert read([(0, 0)]*3+[(1, 0)])["enclosure"].contains(0)
    for invalid in ([(0, 0)], [(float("nan"), 1)], [(1,)]):
        try:
            read(invalid)
        except ValueError:
            continue
        raise AssertionError("invalid mode accepted")

from os_photonics.radius_field import calibrated

with ctx.workprec(192):
    def check(centers, error=0):
        return calibrated(model=model, band_deg=(0, 180), centers=centers,
                          errors=[(error, error)]*len(centers), irradiance_W_m2=1000)

    assert check([(1, 1)], ".01")["status"] == "incompatible"
    # Opposite odd modes have identical constant-probe calibrations.
    empty = check([(0, 0)])
    for sign in (-1, 1):
        other = read([(0, 0), (0, sign)])
        assert empty["enclosure"].contains(other["enclosure"].mid())
    fixed = check([(0, 0), (0, 1)])
    assert fixed["enclosure"].contains(-scale*(arb(2)/3).sqrt())
    assert fixed["spare_norm"] < arb("1e-20")
    # Larger disk accommodates a passive receiver away from its center.
    assert check([(1.01, 0)], ".02")["enclosure"].contains(read([(1, 0)])["enclosure"].mid())
