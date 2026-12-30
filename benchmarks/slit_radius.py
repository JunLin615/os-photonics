"""Certified endpoints for independent drift tolerances. #7 comment 8232030350."""
from decimal import Decimal, localcontext
from functools import lru_cache
import json
from pathlib import Path
from flint import ctx
from slit_disks import prepare, constraints, certify


def bracket(evaluate):
    low, high = Decimal(0), Decimal("5e-5")
    good, bad = evaluate(low), evaluate(high)
    history = []
    if good["status"] != "robust":
        raise ArithmeticError("zero-drift witness required")
    if bad["status"] == "robust":
        return dict(lower=str(high), witness=bad, upper=None)
    if bad["status"] != "excluded":
        return dict(lower=str(low), witness=good, upper=None, unresolved=bad)
    for _ in range(16):
        m = (low+high)/2
        candidate = evaluate(m)
        status = candidate["status"]
        history.append([str(m), status])
        if status == "robust":
            low, good = m, candidate
        elif status == "excluded":
            high, bad = m, candidate
        else:
            break
    return dict(lower=str(low), upper=str(high), witness=good, exclusion=bad,
                history=history, resolved=high-low <= Decimal("1e-9"))


def trial(case):
    models = prepare(case)

    @lru_cache(16)
    def setup(gain, shift):
        return constraints(case, models, str(gain), str(shift))

    for mode in ("gain", "angle", "joint"):
        for i, count in enumerate((2, 4, 16), 1):
            def evaluate(rho):
                groups = setup(0 if mode == "angle" else rho,
                               0 if mode == "gain" else 100*rho)[i]
                records = {}
                state = "robust"
                for label, disks in groups.items():
                    record = records[label] = certify(disks)
                    if record["status"] == "excluded":
                        return dict(status="excluded", label=label, certificate=record)
                    if record["status"] == "unresolved":
                        state = "unresolved"
                return dict(status=state, certificates=records)

            yield dict(mode=mode, gains=count, **bracket(evaluate))


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/slit_geometry.json"
    with ctx.workprec(224), localcontext() as context:
        context.prec = 100
        for result in trial(json.loads(path.read_text())):
            print(json.dumps(result, allow_nan=False), flush=True)
