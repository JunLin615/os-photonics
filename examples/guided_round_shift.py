"""Compare additive and explicit timing allowances on the fixed six gates."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    for line in sys.stdin:
        row = json.loads(line)
        case = row["result"]["input"]
        if row["ratio"] != .04 or case["rounding"]["center_ns"] != 0:
            continue
        for bits in (96, 160):
            case["settings"]["bits"] = bits
            for n in (0, 1, 100, 500, 600, 1000):
                for shift in (False, True):
                    case["rounding"] = dict(center_ns=n, width_ns=n, reading_uW=n, shift=shift)
                    print(json.dumps(assess(**case), allow_nan=False), flush=True)
