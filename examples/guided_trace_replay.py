"""Recheck prior JSONL shutter settings and seek a common calibrated history."""
import json
import sys
from os_photonics.guided_trace_report import assess


if __name__ == "__main__":
    for line, text in enumerate(sys.stdin, 1):
        old = json.loads(text)
        row = assess(source="Synthetic finite-gate film comparison", settings=old["input"], split=1)
        print(json.dumps(dict(line=line, result=row, same=row.get("conditional") == old["result"]),
                         allow_nan=False), flush=True)
