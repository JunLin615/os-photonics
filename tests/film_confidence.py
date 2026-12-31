"""Direct binomial sums, paired missingness and endpoint checks."""
from math import comb, isclose
import json
import subprocess
import sys
from os_photonics import film_clocks

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
out = json.loads(subprocess.check_output(cmd,input=subprocess.check_output(cmd+["--example","clock_confidence"])))["results"]
report = out["counts"]
ci = out["intervals"]
assert ci["study_status"]=="midpoint_mismatch" and len(ci["nodes"])==8
print(ci["nodes"][0])
for row in ci["nodes"]:
    assert row["unknown"]==1
    k = row["definite_pass"]
    lo,hi = row["population_interval"]
    for p,n in [(lo,k),(1-hi,5-k)]:
        if not n:
            assert p==0
        else:
            assert isclose(sum(comb(6,i)*p**i*(1-p)**(6-i) for i in range(n,7)),.05/16)
args = dict(replay=report,confidence_level=.95,sampling=ci["sampling"])
for passes in [[],report["clocks"]["complete"]]:
    report["nodes"][0]["passed"] = passes
    report["nodes"][0]["planned_fraction"] = [len(passes)/6,(len(passes)+1)/6]
    bound = film_clocks.confidence(**args)["nodes"][0]["population_interval"]
    assert bound[int(bool(passes))]==int(bool(passes))
for invalid in [dict(confidence_level=1),dict(sampling="correlated")]:
    try:
        film_clocks.confidence(**dict(args,**invalid))
    except ValueError:
        continue
    raise AssertionError(invalid)
