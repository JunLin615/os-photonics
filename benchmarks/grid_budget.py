"""Fixed cell budget and preselected recovery grids. #7 8238424606."""
import json
from os_photonics.cell_recovery import allocate
from gaussian_recovery import study


def compare():
    candidates = range(16,65)
    cap = 16**3+32**3+64**3
    plans = {str(limit):allocate(candidates=candidates,max_cells=cap,max_amplification=limit)
             for limit in (3,6,None)}
    inputs = [("gaussian5",1,p["grids"]) for p in plans.values()]
    for i,row in enumerate(study(inputs)):
        label = list(plans)[i%len(inputs)]
        plan = plans[label]
        yield dict(**row,cap=label,grids=plan["grids"],cells=plan["cells"],
                   amplification=float(plan["amplification"]),scale=float(plan["scale"]))


if __name__ == "__main__":
    for row in compare():
        print(json.dumps(row,allow_nan=False),flush=True)
