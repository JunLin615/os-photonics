"""Installed multi-frequency coherent port report."""
from .port_report import solve as report


def solve(*, request, slope_per_Hz, **options):
    if not isinstance(request, list) or slope_per_Hz is None:
        raise ValueError("supply a record list and an operator slope per Hz")
    return report(request=request, slope_per_Hz=slope_per_Hz, **options)


if __name__ == "__main__":
    import json
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
