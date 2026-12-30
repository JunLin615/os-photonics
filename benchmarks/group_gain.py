"""Independent calibration exposures for shared drift. #7 comment 8226934145."""
import json
import numpy as np
from os_photonics.port_groups import infer
from spatial_counts import trials
from shell_focus import LIGHT


def experiment(eta=-.75, calibrate=False, models=("none", "calibrated", "reversed")):
    rng = np.random.default_rng(61027)
    for key, end, case, temp, objective, heat, powers in trials(include_power=True):
        if key[-1] != "common":
            continue
        scale = key[2]
        groups = []
        for sign in (1, -1):
            gain = (.96+.02*sign)*scale
            dark = gain*(.002-.001*sign)

            def draw(fraction):
                return int(rng.poisson(dark+gain*fraction))

            group = dict(dark=draw(0), full=draw(1), signals=[])
            groups.append(group)
            for i in (0, 1, 3):
                c = sign*.0005*(i+1)
                drift = case["drift"][i]
                value = (1+c*eta)*(powers[i]+(-1)**i*5e-7)+.8*sign*drift
                group["signals"].append(dict(case["signals"][i], count=draw(value),
                                             slope=c, drift=drift))
            c = .002*sign
            count = draw((1+c*eta)*(.5+sign*5e-6))
            group["signals"].append(dict(coefficients=[.5, 0, 0, 0], error=1e-5, count=count, slope=c))
        for model in models:
            data = [dict(g, signals=g["signals"][:3 if model == "none" else 4]) for g in groups]
            if model == "reversed":
                data[1]["signals"][-1] = dict(data[1]["signals"][-1], slope=.002)
            obs = dict(case["objective"], interval=[temp-.002, temp+.002])
            request = dict(source=case["source"], kind="synthetic", groups=data, observations=[obs],
                           objective=objective, alpha=.05, stationary=True, equal_duration=True,
                           linear_poisson=True, unsaturated=True, segments=16, steps=24, endpoints=True)
            if calibrate:
                request.update(calibrate=True)
            result = infer(**request)
            row = dict(key=key[:3], end=end, model=model, heat_W=heat, request=request, result=result)
            if "interval" in result:
                lo, hi = np.array(result["interval"])*LIGHT["power_W"]
                row.update(covered=bool(lo <= heat <= hi), width_nW=(hi-lo)*1e9)
                for label in ("midpoints", "samples"):
                    sample = result[label]
                    if sample["status"] == "witnessed":
                        row[label+"_gap_nW"] = max(sample["gaps"])*LIGHT["power_W"]*1e9
                        for side in ("lower", "upper"):
                            q = [1]+sample[side]["state"]
                            records = sample[side]["calibrations"]
                            assert len(records) == 2 and records[0]["eta"] == records[1]["eta"]
                            for g, r, intervals in zip(data, records, result["mean_intervals"]):
                                for mean, (l, h) in zip(r["means"], intervals):
                                    assert l <= mean <= h
                                for frame, err, mean in zip(g["signals"], r["response_errors"], r["means"][2:]):
                                    assert abs(err) <= frame["error"]+1e-15
                                    signal = np.dot(frame["coefficients"], q)+err
                                    value = signal*(1+r["eta"]*frame["slope"])+frame.get("drift", 0)*r["xi"]
                                    assert abs(value-(mean-r["dark"])/r["gain"]) <= 1e-12
            yield row


if __name__ == "__main__":
    for row in experiment():
        print(json.dumps(row, allow_nan=False), flush=True)
