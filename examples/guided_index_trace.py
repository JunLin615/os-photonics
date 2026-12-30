"""Replay six gates with optical law, thermal and shutter uncertainties."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    held = [[750, 750], [1000, 100]]
    for line in sys.stdin:
        row = json.loads(line)
        case = row["result"]["input"]
        if row["ratio"] != .04 or case["rounding"]["center_ns"] not in (0, 1000):
            continue
        if case["settings"]["bits"] != 96:
            continue
        for bits, boxes in ((96, [[n, n] for n in (0, 100, 500, 1000)]+held), (160, held)):
            case["settings"]["bits"] = bits
            for box in boxes:
                result = assess(**case, index_micro=box)
                if box == [0, 0]:
                    comparison = dict(result["conditional"])
                    del comparison["index_micro"]
                    if comparison != row["result"]["conditional"]:
                        raise AssertionError("zero index radii changed the comparison")
                print(json.dumps(result), flush=True)
