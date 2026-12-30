"""Post-hoc diagnostic for Mielenz Table 2, provenance in docs/paired.md."""
from itertools import product
import json
from os_photonics.paired_curvature import solve

pairs = [(.10399, .10303), (.31362, .31211), (.58981, .58588)]
for e in (0, .000005, .0005):
    rows = [dict(A=x, B=y, error_A=e, error_B=e) for x, y in pairs]
    query = dict(kind="published", source="https://doi.org/10.6028/jres.076A.040 Table 2",
                 budget_source=f"assumed absolute reading radius {e}", rows=rows)
    out = solve(**query)
    # Independent corner slopes. For a box permitting a straight line
    # the minimum may be interior, below all corner results.
    values = []
    for signs in product((-1, 1), repeat=6):
        a, b, c, d, f, g = [x+s*e for x, s in zip(sum(pairs, ()), signs)]
        values.append(2*((g-d)/(f-c)-(d-b)/(c-a))/(f-a))
    assert out["lower"] <= min(map(abs, values))+1e-12
    if out["lower"] > 0:
        assert abs(out["lower"]-min(map(abs, values))) < 1e-12
    print(json.dumps(dict(query=query, result=out, corners=[min(values), max(values)])))
