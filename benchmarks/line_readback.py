"""Audit recorded sign decisions from the K, L and N synthetic streams."""
import json
import sys
from flint import arb, ctx


def audit(stream):
    floor = arb("1e-28")
    missing, changed, lost = [], [], []
    total = 0
    for i, record in enumerate(map(json.loads, stream)):
        total += 1
        result = record.get("result", record)
        if "force_N" not in result or "signs" not in result:
            missing.append(i)
            continue
        values = list(map(arb, result["force_N"]))
        signs = [1 if x > floor else -1 if x < -floor else 0 for x in values]
        if signs != result["signs"]:
            changed.append(i)
            if 0 not in result["signs"] and 0 in signs:
                lost.append(i)
    return dict(total=total, no_decision_fields=missing, changed=changed, lost=lost)


if __name__ == "__main__":
    with ctx.workprec(224):
        print(json.dumps(audit(sys.stdin)))
