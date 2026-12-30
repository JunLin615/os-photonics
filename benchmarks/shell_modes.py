"""Installed mode budgets. Synthetic comparison #1110 comment 8227503962."""
import json
from os_photonics.shell_study import compare
from os_photonics.utilities import guide
from vector_shell import COARSE, FINE

if __name__ == "__main__":
    case = guide("shell_study")["example"]
    for sign in (-1, 1):
        for d in (.003, .006):
            terms = [dict(order=1, amplitude=[d, 0], angle_deg=17),
                     dict(order=1, amplitude=[0, sign*d], angle_deg=107)]
            limits = [dict(m=1+sign*i, min_power_W=1e-36, relative_field=.005,
                           relative_power=.005) for i in (1, 2, 3)]
            for order in (4, 8):
                request = dict(case, harmonics=terms, coarse=dict(COARSE, order=order),
                               fine=FINE, mode_limits=limits)
                result = compare(**request)
                print(json.dumps(dict(request=request, result=result), allow_nan=False), flush=True)
