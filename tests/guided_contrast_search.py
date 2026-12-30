"""Only exact integer contrast verification can exclude shutter histories."""
from fractions import Fraction as F
from importlib.util import find_spec
from os_photonics.guided_gate_contrast import search, check
from os_photonics.guided_trace_csv import HEADER, parse


def run():
    missing = any(find_spec(x) is None for x in ("numpy", "scipy"))
    for sign in (-1, 1):
        for asymmetric, pieces in ((False, 2), (True, 13)):
            readings = (1500000, 1375000, 500000) if asymmetric else (1000000, 1500000, 1000000)
            for delta in (0, 1):
                data = [f"{sign*x},{w},0,{y+(delta if x==0 else 0)},0" for x, w, y in zip(
                    (-10**9, 0, 10**9), (250000000, 2000000000, 500000000 if asymmetric else 250000000),
                    readings)]
                rows = parse(HEADER+"\n"+"\n".join(data))
                report = search(rows, F(1), pieces=pieces)
                if missing:
                    assert report["status"] == "missing_dependency"
                elif delta:
                    assert report["status"] == "inconsistent", report
                    verified = report["verified"]
                    assert verified == check(rows, verified["weights"], F(1))
                else:
                    assert report["status"] == "unresolved"
    shifted = HEADER+"\n-100000,3000,10000,690000,0\n0,2000,10000,795000,0\n100000,5000,10000,910000,0"
    assert search(parse(shifted), F(1000))["status"] != "inconsistent"


if __name__ == "__main__":
    run()
