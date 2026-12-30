"""Absolute temperature intervals and optical counts. #7 comment 8226016827."""
import json
import numpy as np
from os_photonics.port_counts import infer
from shell_focus import LIGHT
from spatial_counts import trials


def replay():
    direct = {(j, axis, scale, end): (case, temp, objective, power)
              for (j, axis, scale, model), end, case, temp, objective, power in trials()
              if model == "direct"}
    for key, (case, temp, objective, power) in direct.items():
        j, axis, scale, end = key
        other = direct[j, axis, scale, 1-end][1]
        obs = [dict(case["objective"], interval=[t-.002, t+.002]) for t in (temp, other)]
        for name, readings in (("same", obs[:1]), ("opposite", obs[1:]), ("both", obs)):
            request = dict(case, observations=readings, objective=objective)
            result = infer(**request)
            record = dict(key=key, model=name, request=request, result=result,
                          heat_W=power)
            if result["status"] == "bounded":
                lo, hi = np.array(result["interval"])*LIGHT["power_W"]
                record.update(width_W=hi-lo, covered=bool(lo <= power <= hi),
                              passed=bool(lo <= power <= hi and hi-lo <= 1e-9))
            yield record


if __name__ == "__main__":
    for record in replay():
        print(json.dumps(record, allow_nan=False), flush=True)
