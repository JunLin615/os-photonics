"""Independent exposure errors in four-gate raw replay. #1110 comment 8236216709."""
import json
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_segments import replay
from os_photonics.line_gate_set import analyze


def study(stream):
    rng = np.random.default_rng(61554)
    bases = {}

    def counts(z, n):
        return rng.poisson(5+n*abs(z.conj()[:, None]+[1, -1, 1j, -1j])**2/2).tolist()

    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] != "tagged" or row["draw"] >= 2:
            continue
        if row["pair"] not in bases:
            bases[row["pair"]] = prepare(**row["setup"])
        basis = bases[row["pair"]]
        frame = dict(row["frame"], weights=[9, 9, 1, 1])
        truth = list(map(arb, row["truth_N"]))
        floor = arb(frame["floor_N"])
        expected = [1 if v > floor else -1 if v < -floor else 0 for v in truth]
        for tag in (0, 8, 16, 32):
            for direction in (1, -1):
                gates = []
                nominal = []
                for i, k in enumerate((3, 1, -1, -3)):
                    side = np.array([-1, 1])*(1 if i < 2 else -1)
                    pilot = np.exp(1j*.2*side)
                    signal = 1j*pilot*np.exp(1j*(np.array(row["delta"])+row["half"]*side))
                    dose = 2500*(10**6+k*tag)
                    n = dose*(1+direction*(-1)**i*1e-5)
                    gates.append(dict(frame["phases"][i//2], photons=n, pilot_photons=n,
                                      counts=counts(signal, n), pilot_counts=counts(pilot, n)))
                    nominal.append(dose)
                order = rng.permutation(4).tolist()
                raw = [dict(gates[j], direction_only=True, photons=n, pilot_photons=n)
                       for j, n in zip(order, nominal)]
                actual = [order.index(i) for i in range(4)]
                for mode, error in (("bounded", 10), ("locked", 0), ("known", None)):
                    if error is None:
                        result = replay(basis=basis, **dict(frame, phases=gates, alpha=.004))
                    else:
                        result = analyze(basis=basis, frame=dict(frame, phases=raw), dark=5, label_alpha=.001,
                                         independent_schedule=True, whole_records=True,
                                         independent_arms=True, pair_error_ppm=error)
                    possible = result.get("orders", [actual])
                    covered = "force_N" in result and all(arb(x).contains(y)
                                                          for x, y in zip(result["force_N"], truth))
                    decided = result["status"] in ("same", "opposite")
                    yield dict(index=index, ppm=tag, direction=direction, order=order, mode=mode,
                               retained=actual in possible, matchings=len(possible),
                               covered=covered, decided=decided, wrong=decided and result["signs"] != expected,
                               status=result["status"], force_N=result.get("force_N"), signs=result.get("signs"))


if __name__ == "__main__":
    with ctx.workprec(224):
        for result in study(sys.stdin):
            print(json.dumps(result, allow_nan=False))
