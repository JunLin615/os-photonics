"""Replay six gates with optical phase corrections and independent layer factors."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    for line in sys.stdin:
        row = json.loads(line)
        case = row["result"]["input"]
        if row["ratio"] not in (.04, .0425, .045) or case["rounding"]["center_ns"] != 0:
            continue
        case["settings"]["signed"] = "ordered"
        for bits in (96, 160):
            case["settings"]["bits"] = bits
            for n in ((0, 1, 100, 500, 600, 1000) if row["ratio"] == .04 else (0,)):
                case["rounding"] = dict(center_ns=n, width_ns=n, reading_uW=n, shift="center")
                result = assess(**case, phase=True)
                print(json.dumps(dict(ratio=row["ratio"], result=result)), flush=True)
