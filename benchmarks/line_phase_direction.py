"""Change only nominal photon levels. #1110 comment 8236188705."""
import json
import sys
from flint import arb, ctx
from os_photonics.line_force import prepare
from os_photonics.line_segments import replay


def study(stream):
    bases = {}
    for index, row in enumerate(map(json.loads, stream)):
        if row["mode"] != "tagged":
            continue
        if row["pair"] not in bases:
            bases[row["pair"]] = prepare(**row["setup"])
        basis = bases[row["pair"]]
        frame = row["frame"]
        floor = arb(frame["floor_N"])
        expected = [1 if arb(v) > floor else -1 if arb(v) < -floor else 0 for v in row["truth_N"]]
        original = None
        for factor in (.5, 1, 2):
            for mode in ("direction", "locked"):
                phases = [dict(p, photons=int(factor*p["photons"]), pilot_photons=int(factor*p["pilot_photons"]))
                          for p in frame["phases"]]
                if mode == "direction":
                    phases = [dict(p, direction_only=True) for p in phases]
                result = replay(basis=basis, **dict(frame, phases=phases))
                if mode == "direction":
                    if original is not None:
                        assert original == result
                    original = result
                phase_ok = "imaginary" in result and all(arb(x).contains(arb(v))
                                        for x, v in zip(result["imaginary"], row["imaginary"]))
                covered = "force_N" in result and all(arb(x).contains(arb(v))
                                        for x, v in zip(result["force_N"], row["truth_N"]))
                decided = result["status"] in ("same", "opposite")
                yield dict(index=index, factor=factor, mode=mode, phase_ok=phase_ok, covered=covered,
                           decided=decided, wrong=decided and result["signs"] != expected,
                           status=result["status"], force_N=result.get("force_N"), signs=result.get("signs"))


if __name__ == "__main__":
    with ctx.workprec(224):
        for result in study(sys.stdin):
            print(json.dumps(result, allow_nan=False))
