"""Compare signed and single exposures for the independent layer replay."""
import argparse
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--continuous", action="store_true")
    parser.add_argument("--corners", action="store_true")
    args = parser.parse_args()
    for text in sys.stdin:
        row = json.loads(text)
        if row["result"]["input"]["settings"]["bits"] != 96:
            continue
        case = row["result"]["input"]
        old = row["result"]["conditional"]["lower_W"]
        case["settings"]["signed"] = "corners" if args.corners else ("continuous" if args.continuous else True)
        report = assess(**case)
        new = report["conditional"]["lower_W"]
        gain = [a-b for a, b in zip(new, old, strict=True)]
        if min(gain) < 0:
            raise AssertionError("lost a single-gate floor")
        print(json.dumps(dict(ratio=row["ratio"], result=report,
                              improved=sum(g > 0 for g in gain), max_gain_W=max(gain))), flush=True)
