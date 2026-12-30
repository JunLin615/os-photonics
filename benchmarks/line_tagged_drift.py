"""Combine shutter and target-weight errors at fixed photon budget. #1110 comment 8234737613."""
import json
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare, replay
from os_photonics.line_segments import replay as segmented


arms = (("signal", "counts", "photons", 1), ("pilot", "pilot_counts", "pilot_photons", -1))


def shutter(gate, ratio, rng):
    phase = dict(gate, equal_dark=False, backgrounds={},
                 timing=dict(weight_distance_s=0., max_rate_rad_s=0., common_quadrature_weights=True))
    del phase["synchronous"]
    for name, field, scale, direction in arms:
        n = gate[scale]
        change = round(n*ratio)
        baseline = round(n*.022)
        # The tagged input includes five mean dark counts in each arm.
        dark = baseline-5+direction*change*np.array([1, -1, -1, 1])
        phase[field] = (np.array(gate[field])+rng.poisson(dark, (2, 4))).tolist()
        phase["backgrounds"][name] = dict(dark_counts=rng.poisson(10*baseline, (2, 4)).tolist(),
                                          dark_duration_ratio=10, efficiency_error=0.,
                                          stable_dark=False, dark_change_counts=change)
    return phase


def pooled(phase, gates):
    combined = dict(phase, equal_dark=False, backgrounds={})
    for name, field, scale, direction in arms:
        assert sum(g[scale] for g in gates) == phase[scale]
        combined[field] = np.sum([g[field] for g in gates], axis=0).tolist()
        darks = [g["backgrounds"][name] for g in gates]
        combined["backgrounds"][name] = dict(
            darks[0], dark_counts=np.sum([r["dark_counts"] for r in darks], axis=0).tolist(),
            dark_change_counts=sum(r["dark_change_counts"] for r in darks))
    return combined


def study(stream):
    rng = np.random.default_rng(61545)
    bases = {}
    for row in map(json.loads, stream):
        if row["mode"] == "pooled":
            aggregate = row["frame"]
        if row["mode"] != "tagged":
            continue
        key = json.dumps(row["setup"], sort_keys=True)
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        frame = row["frame"]
        assert frame["power"] == aggregate["power"]
        floor = arb(frame["floor_N"])
        for drift in (.002, .02):
            gates = [shutter(g, drift, rng) for g in frame["phases"]]
            exact = dict(frame, phases=gates)
            uncertain = dict(exact, weight_ranges=[[".89", ".91"], [".09", ".11"]])
            full = dict(aggregate, phase=pooled(aggregate["phase"], gates))
            for mode, data in (("tagged", exact), ("uncertain", uncertain), ("pooled", full)):
                method = replay if mode == "pooled" else segmented
                result = method(basis=bases[key], **data)
                force = list(map(arb, result.get("force_N", [])))
                signs = [1 if v > floor else -1 if v < -floor else 0 for v in force]
                covered = len(force) == 2 and all(v.contains(arb(x)) for v, x in zip(force, row["truth_N"]))
                phase_ok = "imaginary" in result and all(arb(v).contains(arb(x))
                            for v, x in zip(result["imaginary"], row["imaginary"]))
                yield dict(row, frame=data, mode=mode, drift=drift, result=result, covered=covered,
                           phase_covered=phase_ok, readback=signs, consistent=signs == result.get("signs", []))


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study(sys.stdin):
            print(json.dumps(record, allow_nan=False))
