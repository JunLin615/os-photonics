"""Read guided_forecast.py JSON on stdin and compare with continuum."""
import json
import sys
from os_photonics.guided_refine import refine_response
from guided_inertia import continuum, errors, F0


def control():
    def triple(h):
        d = 1j+h*h
        term = (2+h*h)/d
        return term+3*h*h, term, d
    result = refine_response(coarse=triple(1), fine=triple(.5))
    assert abs(result["projected"]+2j) < 1e-14
    assert abs(result["direct"]+2j) > .01
    try:
        refine_response(coarse=(0, 0, 4), fine=(0, 0, 1))
    except ValueError:
        pass
    else:
        raise AssertionError("singular extrapolation accepted")


def report(rows):
    assert [(r["divisions"], r["frequency_Hz"]) for r in rows] == [
        (n, r*F0) for n in (4, 8) for r in (.96, .98, .99, 1.01, 1.02, 1.04)]
    for n in (4, 8):
        for key in ("raw", "direct", "projected"):
            residuals = []
            for row in rows:
                if row["divisions"] == n:
                    heat, pressure = row[key]
                    reference = continuum(row["frequency_Hz"])
                    residuals.append(errors((complex(*heat), complex(*pressure)), reference))
            counts = [sum(v <= .05 for v in axis) for axis in zip(*residuals)]
            print(n, key, counts, list(map(max, zip(*residuals))))


if __name__ == "__main__":
    control()
    report(json.load(sys.stdin))
