"""Nonlinear replay with independent depth changes to readout, source and feedback."""
import numpy as np
from os_photonics.guided_periodic import periodic
from os_photonics.guided_split import split_power
from os_photonics.guided_replay import replay
from guided_feedback import DATA, case, MECH
from guided_replay import bands


def study(power, amplitude, ratio):
    probe = dict(DATA["coating"], valid_K=[300., 320.],
                 layers=[dict(DATA["coating"]["layers"][0], expansion_per_K=0.)])
    hz = ratio*float(np.sqrt(1e3))/4e-4
    shared = dict(**MECH, frequency_Hz=hz, coating=probe, phases=64)
    records = {}
    for n in (4, 8, 16, 32):
        spec = case(n, power)
        r = periodic(**spec, **shared, peak_W=power*amplitude, order=12)
        print(n, r["status"], flush=True)
        if r["status"] != "computed":
            return
        field = np.array([r["positive"][:2], r["negative"][:2]]).T
        records[n] = r, field
    ref = records[32][1]
    good = abs(ref-records[16][1]) <= .005*abs(ref)+1e-11
    print("ref, resolved", ref, good)

    def read(q):
        source = case(q.shape[1], power)
        result = replay(**shared, thermal=source["thermal"], bath_K=300., power_W=q, subdivisions=1)
        print(q.shape[1], result["status"], result.get("power_floor_W"), result["envelope"]["interval_K"])
        return bands(result["field"]) if result["status"] == "computed" else None

    for n, (r, field) in records.items():
        q = r["power_W"]
        control = read(q)
        if control is None:
            return
        np.testing.assert_allclose(control, field, atol=1e-14, rtol=0.)
    for n in (4, 8, 16):
        r, field = records[n]
        t = r["temperature_rise_K"].copy()
        t[0] += 300.
        q = r["power_W"]
        result = split_power(pump=spec["pump"], temperature_K=t, power_W=q, factor=2, phases=64)
        print(n, result["status"], result.get("balance_max_W"), result.get("dropped_max_W"))
        if result["status"] != "computed":
            continue
        assert result["balance_max_W"] < 1e-15
        uniform = read(np.repeat(q/2, 2, axis=1))
        updated = read(result["power_W"])
        if uniform is None or updated is None:
            continue
        fine = records[2*n][1]
        terms = np.array([uniform-field, updated-uniform, fine-updated])
        np.testing.assert_allclose(terms.sum(axis=0), fine-field, rtol=0., atol=1e-18)
        print("readout, heating, feedback, total", terms, fine-field)
        print("coarse to 32", field-ref, "accepted", good & (abs(field-ref) <= .01*abs(ref)+1e-11))


if __name__ == "__main__":
    for args in ((.2, .6, .1), (.2, .6, 1.75), (.6, .2, 1.75)):
        print(args)
        study(*args)
