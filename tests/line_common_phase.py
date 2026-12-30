"""Exercise interior extrema and all four sign combinations."""
from flint import arb, ctx
from os_photonics.line_common_phase import phase_interval

with ctx.workprec(224):
    for a in (-3, 0, 3):
        for b in (-4, 0, 4):
            for r in ("0", ".2", "1.2"):
                hull = phase_interval(arb(a), arb(b), r)
                for j in range(-10, 11):
                    delta = arb(r)*j/10
                    assert hull.overlaps(a*delta.cos()+b*delta.sin())
                if r == "1.2" and a and b:
                    assert hull.contains(5 if a > 0 else -5)
                    assert abs(hull) < arb("5.000001")
    for bad in ("-.1", "1.6"):
        try:
            phase_interval(arb(1), arb(1), bad)
        except ValueError:
            continue
        raise AssertionError(bad)
