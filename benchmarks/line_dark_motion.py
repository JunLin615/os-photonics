"""Phase gate and shutter drift together. #1110 comment 8234550555."""
import json
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare, replay


def study(stream):
    rng = np.random.default_rng(61543)
    bases = {}
    for row in map(json.loads, stream):
        if row["mode"] != "average":
            continue
        key = json.dumps(row["setup"], sort_keys=True)
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        for change in (2*10**7, 2*10**8):
            phase = dict(row["frame"]["phase"], equal_dark=False)
            blanks = {}
            for direction, channel, field in ((1, "signal", "counts"), (-1, "pilot", "pilot_counts")):
                # Original light includes 10 mean dark counts in each arm.
                extra = 220000000-10+direction*change*np.array([1, -1, -1, 1])
                phase[field] = (np.array(phase[field])+rng.poisson(extra, (2, 4))).tolist()
                blanks[channel] = dict(dark_duration_ratio=10, efficiency_error=0.,
                                       dark_counts=rng.poisson(2200000000, (2, 4)).tolist())
            for mode, calibration in (("stable", dict(stable_dark=True)),
                                      ("bounded", dict(stable_dark=False, dark_change_counts=change))):
                backgrounds = {k: dict(v, **calibration) for k, v in blanks.items()}
                data = dict(row["frame"], phase=dict(phase, backgrounds=backgrounds))
                result = replay(basis=bases[key], **data)
                covered = "force_N" in result and all(arb(v).contains(arb(x))
                            for v, x in zip(result["force_N"], row["truth_N"]))
                phase_ok = "imaginary" in result and all(arb(v).contains(arb(x))
                            for v, x in zip(result["imaginary"], row["imaginary"]))
                yield dict(row, frame=data, mode=mode, change=change, result=result,
                           covered=covered, phase_covered=phase_ok)


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study(sys.stdin):
            print(json.dumps(record, allow_nan=False))
