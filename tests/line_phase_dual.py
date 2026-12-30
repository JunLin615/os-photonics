"""Exact centered derivatives and a sharp drift-only example."""
from flint import arb_poly, ctx
from os_photonics.line_phase_dual import budget, excludes

with ctx.workprec(128):
    x = arb_poly([0, 1])
    z = arb_poly()
    args = dict(cosine=(z, z), sine=(arb_poly([3]), z), remainder_N=0, transition=".1",
                raw_degree=0, signed_degree=0, half_error=0, radius_rad=".1",
                multiplier=0, panels=10)
    r = budget(**args)
    assert excludes(r, half_separation_rad=".1", floor_N=".30")
    assert not excludes(r, half_separation_rad=".1", floor_N=".29")
    # F = x cos + 2x sin, E[x]=0. F'-2F = -5x sin.
    args.update(cosine=(x, z), sine=(2*x, z), target=[1, 0, 1, 0],
                slopes=[[0, 0, 0], [-5, 0, 0]], multiplier=2, raw_degree=1)
    r = budget(**args)
    assert r["residual_N_rad"] == 0
    assert excludes(r, half_separation_rad=".1", floor_N=0)
    assert not excludes(r, half_separation_rad="1", floor_N=0)
