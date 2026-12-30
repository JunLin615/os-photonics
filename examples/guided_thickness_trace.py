"""Replay the independent optical and thermal boxes with variable film thickness."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    for text in sys.stdin:
        prior = json.loads(text)
        case = prior["input"]
        if case["index_micro"] != [100, 100] or case["settings"]["bits"] != 96:
            continue
        for bits in (96, 160):
            case["settings"]["bits"] = bits
            for ppm in (0, 1000, 5000, 2500):
                row = assess(**case, thickness_ppm=ppm)
                if ppm == 0 and bits == 96 and row != prior:
                    raise AssertionError("nominal report differs")
                print(json.dumps(row), flush=True)
