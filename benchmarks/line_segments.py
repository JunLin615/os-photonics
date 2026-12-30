"""Read the same counts with and without their gate labels. #1110 comment 8234584450."""
import json
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare, replay
from os_photonics.line_segments import replay as segmented


def study(stream):
    rng = np.random.default_rng(61544)
    bases = {}

    def counts(z, photons):
        return rng.poisson(5+photons*abs(z.conj()[:, None]+[1, -1, 1j, -1j])**2/2).tolist()

    for row in map(json.loads, stream):
        if row["mode"] != "average":
            continue
        key = json.dumps(row["setup"], sort_keys=True)
        if key not in bases:
            bases[key] = prepare(**row["setup"])
        basis = bases[key]
        frame = row["frame"].copy()
        phase = frame.pop("phase")
        gates = []
        for j, sign in enumerate((-1, 1)):
            n = (9*10**9, 10**9)[j]
            m = (89*10**8, 11*10**8)[j]
            side = np.array([sign, -sign])
            reference = np.exp(1j*.2*side)
            light = 1j*np.exp(1j*(np.array(row["delta"])+row["half"]*side))
            gate = dict(phase, counts=counts(reference*light, n), photons=n,
                        pilot_counts=counts(reference, m), pilot_photons=m, synchronous=True)
            del gate["timing"], gate["motion"]
            gates.append(gate)
        sums = {k: np.sum([g[k] for g in gates], axis=0).tolist() for k in ("counts", "pilot_counts")}
        pooled = dict(frame, phase=dict(phase, **sums))
        ordered = dict(frame, phases=gates, weights=[9, 1], constant_power_ratio=True, matched_force_weights=True)
        for mode, data in (("pooled", pooled), ("tagged", ordered), ("swapped", dict(ordered, phases=gates[::-1]))):
            method = replay if mode == "pooled" else segmented
            result = method(basis=basis, **data)
            covered = "force_N" in result and all(arb(v).contains(arb(x))
                        for v, x in zip(result["force_N"], row["truth_N"]))
            phase_ok = "imaginary" in result and all(arb(v).contains(arb(x))
                        for v, x in zip(result["imaginary"], row["imaginary"]))
            yield dict(row, frame=data, mode=mode, result=result, covered=covered, phase_covered=phase_ok)


if __name__ == "__main__":
    with ctx.workprec(224):
        for record in study(sys.stdin):
            print(json.dumps(record, allow_nan=False))
