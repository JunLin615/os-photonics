"""Check the total-count exponent and overlap of physical schedules."""
from flint import arb, ctx
from os_photonics.line_label_risk import error_bounds

with ctx.workprec(224):
    for tag in (0, 1, 2):
        assert error_bounds(photons=1, arms=4, dark=1, tag_ppm=tag, uncertainty_ppm=2) == (.5, .5)
    # 8*(1±.5) light, 4 dark. Two possible totals 8 and 16.
    low, high = error_bounds(photons=2, arms=4, dark=1, tag_ppm=500000)
    assert 0 < low < high and high.overlaps((-(arb(16).sqrt()-arb(8).sqrt())**2).exp())
    lower, upper = error_bounds(photons=2, arms=4, dark=0, tag_ppm=500000)
    assert lower.overlaps(low) and upper < high
