"""Efficiency and dark imbalance in synchronous phase directions. #1110 comment 8236284503."""
import json
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_segments import replay


def study(stream, box=False):
    rng = np.random.default_rng(61555)
    bases = {}
    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] != "tagged" or row["draw"] >= 4:
            continue
        if row["pair"] not in bases:
            bases[row["pair"]] = prepare(**row["setup"])
        basis = bases[row["pair"]]
        frame = row["frame"]
        floor = arb(frame["floor_N"])
        expected = [1 if arb(v) > floor else -1 if arb(v) < -floor else 0 for v in row["truth_N"]]
        for ppm, dark in ((0, 0), (100, 10000), (1000, 1000000), (10000, 10000000)):
            for direction in (-1, 1):
                def counts(z, n, parity):
                    signs = parity*direction*np.array([1, -1, -1, 1])
                    light = n*abs(z.conj()[:, None]+[1, -1, 1j, -1j])**2/2
                    return rng.poisson(5+dark*(signs > 0)+light*(1+signs*ppm*1e-6)).tolist()

                phases = []
                for gate, sign in zip(frame["phases"], (-1, 1)):
                    side = np.array([sign, -sign])
                    pilot = np.exp(1j*.2*side)
                    signal = 1j*pilot*np.exp(1j*(np.array(row["delta"])+row["half"]*side))
                    phases.append(dict(gate, direction_only=True, counts=counts(signal, gate["photons"], 1),
                                       pilot_counts=counts(pilot, gate["pilot_photons"], -1)))
                errors = dict(efficiency_ppm=ppm, dark_difference=dark)
                bounded = [dict(p, arm_errors=errors, equal_dark=False) for p in phases]
                cases = [("bounded", bounded), ("locked", phases)]
                if box:  # #1110 comment 8236321151
                    cases.append(("box", [dict(p, arm_box=True) for p in bounded]))
                for mode, data in cases:
                    out = replay(basis=basis, **dict(frame, phases=data))
                    phase_ok = "imaginary" in out and all(arb(x).contains(arb(v))
                                              for x, v in zip(out["imaginary"], row["imaginary"]))
                    covered = "force_N" in out and all(arb(x).contains(arb(v))
                                              for x, v in zip(out["force_N"], row["truth_N"]))
                    decided = out["status"] in ("same", "opposite")
                    yield dict(index=index, ppm=ppm, dark=dark, direction=direction, mode=mode,
                               phase_ok=phase_ok, covered=covered, decided=decided,
                               wrong=decided and out["signs"] != expected, status=out["status"],
                               force_N=out.get("force_N"), signs=out.get("signs"))


if __name__ == "__main__":
    with ctx.workprec(224):
        for result in study(sys.stdin, box=sys.argv[1:] == ["--box"]):
            print(json.dumps(result, allow_nan=False))
