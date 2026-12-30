"""Replay finite-gate inputs with stated additional rounding allowances."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    for text in sys.stdin:
        row = json.loads(text)
        if row["input"]["bits"] != 96:
            continue
        for radius in (0, 1, 100, 500):
            rounding = dict(center_ns=radius, width_ns=radius, reading_uW=radius)
            result = assess(**row["result"]["input"], rounding=rounding)
            if radius == 0 and result["conditional"] != row["result"]["conditional"]:
                raise AssertionError("zero rounding changed the comparison")
            print(json.dumps(dict(ratio=row["ratio"], result=result), allow_nan=False), flush=True)
