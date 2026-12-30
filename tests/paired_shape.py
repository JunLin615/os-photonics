from os_photonics.paired_shape import solve


def check(pairs):
    return solve(source="unit", kind="synthetic", budget_source="exact",
                 rows=[dict(A=x, B=y, error_A=0, error_B=0) for x, y in pairs])


for name in ("concave", "convex"):
    assert check([(0, .1), (.5, .5), (1, .9)])[name]["status"] == "compatible"
    assert check([(.2, .1), (.2, .2)])[name]["status"] == "excluded"
    assert check([(0, 1), (1, 1)])[name]["status"] == "compatible"
assert check([(.2, .5), (.8, .95)])["convex"]["status"] == "excluded"
assert check([(.2, .1), (.8, .7)])["concave"]["status"] == "excluded"
