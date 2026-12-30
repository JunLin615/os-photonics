"""One additional thermal or optical reading. #7 comment 8226061914."""
import json
import numpy as np
from os_photonics.port_counts import infer
from shell_focus import LIGHT
from spatial_counts import trials


def replay():
    trials_by_key = {(j, axis, scale, end): (case, temp, objective, power, cross)
                     for (j, axis, scale, model), end, case, temp, objective, power, cross
                     in trials(with_cross=True) if model == "common"}
    for key, (case, temp, objective, power, cross) in trials_by_key.items():
        j, axis, scale, end = key
        other = trials_by_key[j, axis, scale, 1-end][1]
        for name, indices in (("cross", [0, 1]), ("sum", [0, 1, 2]), ("phase", [0, 1, 3])):
            for label, t in (("same", temp), ("opposite", other)):
                observations = [dict(case["objective"], interval=[t-.002, t+.002])]
                if name == "cross":
                    observations.append(cross)
                request = dict(case, observations=observations, objective=objective, witness=True,
                               signals=[case["signals"][i] for i in indices],
                               drift=[case["drift"][i] for i in indices],
                               alpha=.05*((len(indices)+2)/6))
                result = infer(**request)
                record = dict(key=key, model=name, temperature=label, request=request,
                              result=result, heat_W=power)
                if result["status"] == "bounded":
                    lo, hi = np.array(result["interval"])*LIGHT["power_W"]
                    record.update(width_W=hi-lo, covered=bool(lo <= power <= hi),
                                  passed=bool(lo <= power <= hi and hi-lo <= 1e-9))
                    for side in ("lower", "upper"):
                        endpoint = result[side]
                        c, = endpoint["calibrations"]
                        q = np.r_[1., endpoint["state"]]
                        for n, (row, drift) in enumerate(zip(request["signals"], request["drift"]), 2):
                            prediction = q@row["coefficients"]+drift*c["xi"]+c["errors"][n]
                            np.testing.assert_allclose((c["means"][n]-c["dark"])/c["gain"],
                                                       prediction, atol=2e-14, rtol=0)
                        for obs in observations:
                            value = q@obs["coefficients"]
                            excess = max(obs["interval"][0]-value, value-obs["interval"][1])
                            assert excess <= obs["error"]+1e-12
                yield record


if __name__ == "__main__":
    for record in replay():
        print(json.dumps(record, allow_nan=False), flush=True)
