"""Sort whole records only if the worst-side risk allows. #1110 comment 8235936989."""
import json
import sys
import numpy as np
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_gate_dose import sorted_replay
from os_photonics.line_segments import replay


def study(stream, selective=False, extra=False):
    bases = {}
    rng = np.random.default_rng(61551)

    def counts(z, n):
        return rng.poisson(5+n*abs(z.conj()[:, None]+[1, -1, 1j, -1j])**2/2).tolist()

    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] != "tagged":
            continue
        if row["pair"] not in bases:
            bases[row["pair"]] = prepare(**row["setup"])
        basis = bases[row["pair"]]
        frame = row["frame"]
        truth = list(map(arb, row["truth_N"]))
        floor = arb(frame["floor_N"])
        expected = [1 if v > floor else -1 if v < -floor else 0 for v in truth]
        for ppm in ((1, 2, 4) if extra else (6, 8, 32)):
            gates = []
            for p, sign in zip(frame["phases"], (-1, 1)):
                side = np.array([sign, -sign])
                pilot = np.exp(1j*.2*side)
                signal = 1j*pilot*np.exp(1j*(np.array(row["delta"])+row["half"]*side))
                n = 5000*(10**6-sign*ppm)
                gates.append(dict(p, photons=n, pilot_photons=n, counts=counts(signal, n),
                                  pilot_counts=counts(pilot, n)))
            for order in ([0, 1], [1, 0]):
                raw = [dict(p, counts=gates[i]["counts"], pilot_counts=gates[i]["pilot_counts"])
                       for p, i in zip(gates, order)]
                out = sorted_replay(basis=basis, frame=dict(frame, phases=raw), dark=5, label_alpha=.001,
                                    selective=selective, independent_arms=True, whole_records=True, independent_schedule=True)
                orders = [c["order"] for c in out["candidates"]]
                controls = [] if selective else [replay(basis=basis, **dict(frame, phases=g, alpha=out["force_alpha"]))
                            for g in (raw, gates)]
                for mode, result in zip(("sort", "locked", "truth"), [out]+controls):
                    covered = "force_N" in result and all(arb(x).contains(y)
                                                          for x, y in zip(result["force_N"], truth))
                    decided = result["status"] in ("same", "opposite")
                    yield dict(index=index, ppm=ppm, order=order, mode=mode, assignments=orders,
                               retained=order in orders, covered=covered, decided=decided,
                               wrong=decided and result["signs"] != expected,
                               force_N=result.get("force_N"), signs=result.get("signs"))


if __name__ == "__main__":
    with ctx.workprec(224):
        for row in study(sys.stdin):
            print(json.dumps(row, allow_nan=False))
