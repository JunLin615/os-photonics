"""A feasible midpoint despite two individually separated vertices."""
from fractions import Fraction
from os_photonics.source_hull import separate
from os_photonics.source_separator import verify

args = dict(bands=[[0., 0.]], base=[.5, .5], limit=.25)
vertices = [[[-1., -2.]], [[1., 2.]]]
for row in vertices:
    assert separate(vertices=[row], **args)["status"] == "excluded"
assert separate(vertices=vertices, **args)["status"] == "unresolved"
# Each vertex can place its zero on a different source, but movement
# forbids either extreme. With unlimited movement there is no exclusion.
positive = [[[1., 0.]], [[0., 1.]]]
out = separate(vertices=positive, **args)
assert out["status"] == "excluded"
for row, z, gap in zip(positive, out["adjustments"], out["gaps"]):
    assert verify(matrix=row, weights=out["weights"], adjustment=z, **args) == Fraction(gap) > 0
assert separate(vertices=positive, **dict(args, limit=1.))["status"] == "unresolved"
# More rows than sources and different units.
mixed = [[[1., 0.], [1e-12, 1e-12], [0., 7.]],
         [[0., 1.], [1e-12, 1e-12], [7., 0.]]]
assert separate(vertices=mixed, bands=[[0, 0], [0, 2e-12], [0, 7]],
                base=[.5, .5], limit=.25)["status"] == "excluded"
