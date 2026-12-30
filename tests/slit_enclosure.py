"""Low harmonics and exact angular averages for the installed ball solver."""
from flint import arb, acb, ctx
from os_photonics.radial_enclosure import slit

with ctx.workprec(192):
    a, b, c, d = acb(1, 1), acb(-1, 2), acb(0, 1), acb(3, -2)
    result = dict(driven=[(a, b), (c, d)], amplitude_tail=arb(0))
    for half in (0, 15, 60):
        row = slit(result, angles_deg=[66], offset_deg=-6, half_deg=half, gain=(1, -1))[0]
        h = half*arb.pi()/180
        cos1 = arb(1)/2 if half == 0 else h.sin()/(2*h)
        cos2 = -arb(1)/2 if half == 0 else -(2*h).sin()/(4*h)
        for value, x, y, u, v in ((row[0], a, b, c, d), (row[1], b, a, d, c)):
            exact = acb(1, -1)*(3*(x+y*cos1)+5*(u*cos1+v*cos2))/2
            assert value.overlaps(exact) and value.rad() < arb("1e-45")
    try:
        slit(result, angles_deg=[1], half_deg=1, offset_deg=-1)
    except ValueError:
        pass
    else:
        raise AssertionError("out-of-range slit accepted")
