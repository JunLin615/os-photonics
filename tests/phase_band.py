"""A spectrally varying phase can reverse a nonzero common-phase average."""
from flint import arb, ctx
from os_photonics.radial_band import phase_bounds

with ctx.workprec(224):
    support = arb(-99).union(arb(101))
    for sign in (1, -1):
        bounds = phase_bounds(support_N=sign*support, average_N=arb(sign), error_rad=".3")
        assert sign*bounds["common_N"] > 0
        witness = sign*(101*arb(".3").cos()-99)/2
        assert witness*sign < 0
        assert bounds["varying_N"].contains(witness)
        assert not bounds["common_N"].overlaps(witness)
    for phase in ("0", ".1", "1", "3.2", "8"):
        b = phase_bounds(support_N=support, average_N=arb(1), error_rad=phase)
        assert b["common_N"].overlaps(arb(phase).cos())
        assert b["varying_N"].overlaps(arb(phase).cos())
    for bad in (dict(error_rad="-1"), dict(average_N=arb(200)), dict(bits=10)):
        try:
            phase_bounds(**dict(dict(support_N=support, average_N=arb(1), error_rad="0"), **bad))
        except ValueError:
            continue
        raise AssertionError(bad)
