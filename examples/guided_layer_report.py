"""Read one installed report per line and compare all solver outputs with the API."""
import json
import sys
from os_photonics.guided_layer_report import assess


if __name__ == "__main__":
    for line in sys.stdin:
        report = json.loads(line)
        if report != assess(**report["input"]):
            raise AssertionError("CLI and API differ")
        print(json.dumps(report, allow_nan=False), flush=True)
