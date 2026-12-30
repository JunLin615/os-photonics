"""Compare signed and single exposures for the independent layer replay."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    for text in sys.stdin:
        row = json.loads(text)
        if row["input"]["bits"] != 96:
            continue
        case = row["result"]["input"]
        old = row["result"]["conditional"]["lower_W"]
        case["settings"]["signed"] = True
        report = assess(**case)
        new = report["conditional"]["lower_W"]
        gain = [a-b for a, b in zip(new, old, strict=True)]
        if min(gain) < 0:
            raise AssertionError("lost a single-gate floor")
        print(json.dumps(dict(ratio=row["ratio"], result=report,
                              improved=sum(g > 0 for g in gain), max_gain_W=max(gain))), flush=True)
