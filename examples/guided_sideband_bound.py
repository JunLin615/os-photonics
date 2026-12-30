"""Synthetic local sideband bounds including support and phase sampling."""
import numpy as np
from os_photonics.guided_periodic import periodic
from os_photonics.guided_sideband_bound import sideband_bound
from guided_feedback import DATA, case, MECH


def study(analytic=False):
    probe = dict(DATA["coating"], valid_K=[300., 320.],
                 layers=[dict(DATA["coating"]["layers"][0], expansion_per_K=0.)])
    for power in (.2, .6):
        for amplitude in (.01, .2, .6):
            for ratio in (.1, 1.75):
                hz = ratio*float(np.sqrt(1e3))/4e-4
                spec = case(8, power)
                result = periodic(**spec, **MECH, frequency_Hz=hz, peak_W=power*amplitude,
                                  order=12, phases=64, coating=probe)
                print(power, amplitude, ratio, result["status"])
                if result["status"] != "computed":
                    continue
                pair = []
                for n in ((512, 1024) if analytic else (256, 512)):
                    r = sideband_bound(thermal=spec["thermal"], power_W=result["power_W"],
                                       frequency_Hz=hz, bath_K=300., pump=spec["pump"],
                                       incident_W=power, peak_W=power*amplitude,
                                       subdivisions=4, phases=n if analytic else 1024, radius_K=.01,
                                       samples=512 if analytic else n, pump_strip=.1 if analytic else None,
                                       coating=probe, mechanics=MECH, strip=.1, orders=[1, -1, 2, -2])
                    print(n, r["status"])
                    if r["status"] != "bounded":
                        pair.append(np.zeros((4, 2, 2), bool))
                        continue
                    fields = r["field"]
                    errors = np.stack(np.broadcast_arrays(*[r[k] for k in
                                      ("index_error", "motion_error", "alias_error", "error")]))
                    print(fields, errors)
                    pair.append((errors <= .01*abs(fields)+1e-11).reshape(4, 2, 2))
                yield np.array(pair)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--pump-strip", action="store_true")
    print("counts", np.array(list(study(parser.parse_args().pump_strip))).sum(axis=(0, 4)))
