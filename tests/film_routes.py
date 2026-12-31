"""Compare directed deposition with exhaustive interleavings on a synthetic plate."""
from itertools import permutations, product
import subprocess, json, sys
from os_photonics import film_grid

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = film_grid.route_example()
out = json.loads(subprocess.check_output(cmd,input=subprocess.check_output(cmd+["--example","routes"])))["results"]
assert out == film_grid.recipes(**job)
print(out["minimum_cost"],out["orders"][0]["deposition"])
assert out["minimum_cost"]==[20.9]*2
assert out["orders"][0]["deposition"]["flips"]==2
job["deposition"]["max_flips"] = 1
blocked = film_grid.recipes(**job)
assert blocked["feasible_count"]==[0,0] and blocked["best"] is None
assert blocked["orders"][0]["grid"]["feasible_count"]==[3,3]
for keys in product("LH",repeat=5):
    for cap in range(5):
        paths = {}
        for p in permutations(range(5)):
            if not (p.index(1)<p.index(0) and p.index(2)<p.index(3)<p.index(4)):
                continue
            pairs = list(zip(p,p[1:]))
            flips = sum((i<2)!=(j<2) for i,j in pairs)
            if flips<=cap:
                paths[p] = .25*flips+sum(0 if keys[i]==keys[j] else
                                         3 if keys[i]=="H" else 2 for i,j in pairs)
        best = film_grid._path(keys,2,2,.25,{"H":{"L":3}},cap)
        if paths:
            assert best["cost"]==min(paths.values())==paths[tuple(best["indices"])]
        else:
            assert best is None
