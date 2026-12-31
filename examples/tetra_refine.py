"""Synthetic optical/thermal grid comparison, holding physical interfaces fixed."""
from os_photonics import workflow
import numpy as np

for n in (1,2,3):
    job = workflow.example("tetra")
    grid = job["steps"][0]["arguments"]
    grid["axes_nm"] = [np.r_[np.linspace(a,b,n+1),np.linspace(b,c,n+1)[1:]].tolist()
                       for a,b,c in grid["axes_nm"]]
    grid["regions"] = [[["base"]*n+["film"]*n]*(2*n)]*(2*n)
    out = workflow.solve(**job)["results"]
    print(n,out["status"],out["history"][-1],out["region_heat_W"])
