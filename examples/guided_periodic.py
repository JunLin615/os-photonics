"""Finite-amplitude harmonic balance compared with the AC small-signal result."""
import numpy as np
from os_photonics.guided_periodic import periodic
from guided_feedback import DATA, case, MECH, trial


def study(power):
    small = trial(8, power)
    probe = dict(DATA["coating"], valid_K=[300., 320.],
                 layers=[dict(DATA["coating"]["layers"][0], expansion_per_K=0.)])
    for amplitude in (.01, .2, .6):
        for i, ratio in enumerate((.1, 1.75)):
            hz = ratio*float(np.sqrt(1e3))/4e-4
            results = [periodic(**case(8, power), **MECH, frequency_Hz=hz, peak_W=power*amplitude,
                                order=n, phases=m, coating=probe) for n, m in ((6, 32), (12, 64))]
            for row in results:
                print(power, amplitude, ratio, row["status"], row.get("stage"),
                      row.get("cell_range_K"), row.get("surface_range_K"), row.get("omitted_power_max_W"))
            if any(row["status"] != "computed" for row in results):
                yield np.zeros((3, 2), bool)
                continue
            lo, ref = [np.array([row["positive"][:2], row["negative"][:2]]).T for row in results]
            resolved = abs(ref-lo) <= .005*abs(ref)+1e-11
            changes = amplitude/.01*small[2*i, 0]-ref[0]
            print("harmonics", ref, "change", ref-lo, "linear error", changes)
            yield np.vstack((resolved, resolved[0] & (abs(changes) <= .01*abs(ref[0])+1e-11)))


if __name__ == "__main__":
    for power in (.2, .6):
        counts = np.array(list(study(power))).reshape(3, 2, 3, 2).sum(axis=(1, 3))
        print("counts", power, counts)
