"""Hold out all additional force readings. #1110 comment 8233607253."""
import json
import sys
from os_photonics.jones_steps import force_sign


def trial(row):
    exact = "tangent" not in row
    if row["swap"] or (exact and row["depth"] != 32):
        return
    force, *others = row["channels"]
    if force["quantity"] != "axial_N":
        raise ValueError("expected force calibration first")
    floor = 1e-28
    for count in (1, 2):
        case = [dict(r, observations=r["observations"][:count]) for r in others]
        radius = 0 if exact or count == 1 else 1/64
        fit = force_sign(source="synthetic hidden force", channels=case, depth=32,
                         force_values=force["values"], force_errors=force["errors"],
                         resolution_N=floor, step_tangent_radius=radius)
        truth = force["observations"][0][1]
        sign = 1 if truth > floor else -1 if truth < -floor else 0
        yield dict(j=row["j"], first_rad=row["first_rad"], scale=row["scale"],
                   tangent=row.get("tangent", 0), frames=count, resolution_N=floor,
                   truth_N=truth, truth_sign=sign, fit=fit)


if __name__ == "__main__":
    for line in sys.stdin:
        for result in trial(json.loads(line)):
            print(json.dumps(result, allow_nan=False), flush=True)
