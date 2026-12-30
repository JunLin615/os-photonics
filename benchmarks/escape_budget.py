"""Direct simultaneous tolerance and independent active direction replay. #7 8236265529."""
import json
import numpy as np
from os_photonics.return_fringes import curvature
from os_photonics.strip_budget import limit
from escape_fringes import models, grid
from escape_margin import metrics, transmission
from fringe_bounds import limits
from strip_y import LINES


def study():
    model = list(models(16,32))
    error = np.array([v["gauss"]+v["interpolation"] for v in limits(32)])[:,None,None]
    curvature_bound = np.array(list(map(curvature,model))).reshape(3,2,1)
    for step in (1.,.1,.01):
        h = np.linspace(499500,500500,round(1000/step)+1)
        r = limit(depths_nm=h, transmission=grid(model,h), node_error=error,
                  interpolation_error=curvature_bound*np.diff(h).max()**2/8,
                  electron_weights=[w*eta for w,a,p,l,eta in LINES], ceiling=.08, signal_floor=.70)
        assert .001 < r["safe"]["radius"] <= r["upper"]["radius"] < .005
        for label in ("safe","upper"):
            case = r[label]
            radius = case["radius"]+(1e-8 if label == "upper" else 0.)
            left = np.array([0,.5,1])+radius*np.array(case["direction"])
            direct = metrics(transmission(case["depth_nm"],32),left)
            case["direct"] = direct
            assert direct["share"] <= .08 and (direct["signal"] < .70) == (label == "upper")
        yield dict(step=step,**r)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
