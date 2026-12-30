"""Add a second, disjoint pair of probe steps. #1110 comment 8231863086."""
import json
import sys
from radial_probes import run

if __name__ == "__main__":
    for line in sys.stdin:
        record = json.loads(line)
        record["wide"] = run(record["query"], [-.002, .002, -.001, .001])
        print(json.dumps(record, allow_nan=False), flush=True)
