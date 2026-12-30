"""Hold all total power harmonics fixed and redistribute the depth source."""
import numpy as np
from os_photonics.guided_periodic import periodic
from os_photonics.guided_replay import replay
from guided_feedback import DATA, case, MECH


def bands(field):
    return np.fft.fft(field, norm="forward")[[1, -1, 2, -2]].reshape(2, 2)


def study():
    probe = dict(DATA["coating"], valid_K=[300., 320.],
                 layers=[dict(DATA["coating"]["layers"][0], expansion_per_K=0.)])
    for power in (.2, .6):
        for amplitude in (.01, .2, .6):
            for ratio in (.1, 1.75):
                hz = ratio*float(np.sqrt(1e3))/4e-4
                spec = case(8, power)
                common = dict(**MECH, frequency_Hz=hz, coating=probe)
                result = periodic(**spec, **common, peak_W=power*amplitude, order=12, phases=64)
                print(power, amplitude, ratio, result["status"])
                if result["status"] != "computed":
                    continue
                q = result["power_W"]
                total = q.sum(axis=1, keepdims=True)
                counts = []
                for name, p in (("original", q), ("uniform", total*np.ones((1, 8))/8),
                                ("reverse", q[:, ::-1]), ("static", total*q[0]/total[0])):
                    np.testing.assert_allclose(p.sum(axis=1), total.ravel(), atol=1e-16, rtol=0.)
                    pair = [replay(**common, thermal=spec["thermal"], bath_K=300., power_W=p,
                                   subdivisions=4, phases=n) for n in (64, 256)]
                    print(name, [(r["status"], r["power_floor_W"], r["envelope"]["interval_K"])
                                 for r in pair])
                    if any(r["status"] != "computed" for r in pair):
                        if name == "original":
                            break
                        counts.append(np.zeros((2, 2, 2), bool))
                        continue
                    low, high = [bands(r["field"]) for r in pair]
                    resolved = abs(high-low) <= .005*abs(high)+1e-11
                    r = pair[-1]
                    if name == "original":
                        np.testing.assert_allclose(low, np.array([result["positive"][:2], result["negative"][:2]]).T,
                                                   rtol=0., atol=1e-14)
                        base, ref, good = r, high, resolved
                        continue
                    index = bands(r["reflection"]*base["motion"])-ref
                    motion = bands(base["reflection"]*r["motion"])-ref
                    delta = high-ref
                    print("ref, delta, index, motion, cross", ref, delta, index, motion, delta-index-motion)
                    counts.append(np.stack((resolved & good,
                                           resolved & good & (abs(delta) <= .01*abs(ref)+1e-11))))
                if counts:
                    yield np.array(counts)


if __name__ == "__main__":
    print("counts", np.array(list(study())).sum(axis=(0, 4)))
