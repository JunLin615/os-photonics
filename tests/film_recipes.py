"""Compare optical witnesses with normal-incidence characteristic matrices."""
from math import cos,sin,pi
import subprocess,sys,json
from os_photonics import film_grid

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = film_grid.recipe_example()
raw = subprocess.check_output(cmd+["--example","recipes"])
result = json.loads(subprocess.check_output(cmd,input=raw))["results"]
assert result==film_grid.recipes(**job)
valid = []
for order in result["orders"]:
    keys = order["materials"]
    for leaf in order["grid"]["leaves"]:
        i,j = leaf["indices"]["d"]
        for d in job["ticks_nm"]["d"][i:j+1]:
            powers = []
            for wave in range(595,606):
                E,H = 1,1.5
                for k in reversed(keys):
                    n = job["catalog"][k]["layer"]["n"]
                    t = 2*pi*n*d/wave
                    E,H = E*cos(t)+1j*H*sin(t)/n,H*cos(t)+1j*E*n*sin(t)
                powers.append(abs((E-H)/(E+H))**2)
            passed = max(powers)<=.015
            assert (leaf["status"]=="pass")==passed
            if passed:
                valid.append(len(keys)+4*("L" in keys)+2*("H" in keys)
                    +2*(len(set(keys))-1)+d*(.05*keys.count("L")+.02*keys.count("H")))
assert result["feasible_count"]==[len(valid)]*2 and result["minimum_cost"]==[min(valid)]*2
print(result["counts"],result["minimum_cost"])
partial = film_grid.recipes(**dict(job,max_boxes=6))
a,b = partial["minimum_cost"]
assert partial["status"]=="partial" and a<=min(valid) and (b is None or b>=min(valid))
# Both faces share one setup per material. The cheapest may be thicker.
job.update(substrate=dict(substrate_n=1.5,substrate_thickness_nm=500,coherence=1.),
    sequences=dict(plate=dict(front=[dict(group="d",materials=["L","H"])],
                              back=[dict(group="d",materials=["H"])])))
job["bands"][0]["limits"] = [0,1]
job["catalog"]["H"]["layer"]["bounds_nm"] = [80,140]
best = film_grid.recipes(**job)["best"]
assert best["cost"]==7.4 and best["stack"]["back_layers"][0]["thickness_nm"]==85
