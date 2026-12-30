"""Six-gate replay with joint weight and shift bounds and additional rounding."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    for line in sys.stdin:
        row = json.loads(line)
        case = row["result"]["input"]
        if len(case["settings"]["readings"]) != 6:
            continue
        case["settings"]["signed"] = "joint"
        for radius in ((0, 1, 100, 500) if row["ratio"] == .04 else (0,)):
            extra = dict(center_ns=radius, width_ns=radius, reading_uW=radius)
            report = assess(**case, rounding=extra)
            print(json.dumps(dict(ratio=row["ratio"], result=report)), flush=True)
