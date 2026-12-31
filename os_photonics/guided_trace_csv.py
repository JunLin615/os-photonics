"""Check integer gate CSV data against the synthetic 532 nm comparison."""
import argparse
import csv
from fractions import Fraction
from io import StringIO
import json
from math import nextafter
import re
import sys

from .guided_gate_fit import gate_fit, constant_fit, affine_fit, shifted_fit
from .guided_gate_rounding import _upper
from .guided_trace_report import assess, example as trace_example

HEADER = "center_ns,width_ns,jitter_ns,reading_uW,error_uW"


def example():
    case = trace_example()
    del case["settings"]["readings"]
    data = [f"{18000+36000*i},28800,3600,800000,1000" for i in range(4)]
    return dict(case, gates_csv="\n".join([HEADER]+data)+"\n", radius_ppm=5000, phase=True)


def parse(text):
    """Convert signed integer columns to rational SI values."""
    if not isinstance(text, str):
        raise ValueError("supply CSV text")
    reader = csv.reader(StringIO(text), strict=True)
    if next(reader, None) != HEADER.split(","):
        raise ValueError("expected "+HEADER)
    rows = []
    for row in reader:
        if len(row) != 5 or not all(re.fullmatch(r"[+-]?[0-9]+", x) for x in row):
            raise ValueError("expected five integers per row")
        x, w, j, y, e = map(int, row)
        if w <= 0 or min(j, e) < 0:
            raise ValueError("positive widths and nonnegative jitter and error required")
        rows.append((Fraction(x, 10**9), Fraction(w, 10**9), Fraction(j, 10**9),
                     Fraction(y, 10**6), Fraction(e, 10**6)))
    if not rows:
        raise ValueError("no gates")
    return rows


def _budgets(rows, slope):
    outer, inner = [], []
    for x, w, j, y, e in rows:
        center, width, reading = map(float, (x, w, y))
        shift = abs(x-Fraction(center))+abs(w-Fraction(width))/4
        cost = abs(y-Fraction(reading))+slope*shift
        base = [center, width, _upper(j), reading]
        outer.append(base+[_upper(e+cost)])
        remainder = max(Fraction(0), e-cost)
        low = float(remainder)
        inner.append(base+[nextafter(low, 0.) if low > remainder else low])
    return outer, inner


def margins(rows, fit):
    """Check shifted means directly, extending the endpoint powers constantly."""
    times = list(map(Fraction, fit["time_s"]))
    power = list(map(Fraction, fit["power_W"]))
    gain, offset = Fraction(fit["gain"]), Fraction(fit["offset_W"])

    def integral(t):
        if t <= times[0]:
            return power[0]*(t-times[0])
        area = Fraction(0)
        for i, (a, b) in enumerate(zip(times, times[1:])):
            h = min(t, b)-a
            area += h*(power[i]+h*(power[i+1]-power[i])/(2*(b-a)))
            if t <= b:
                return area
        return area+power[-1]*(t-times[-1])

    shifts = fit.get("jitter_s") or [0]*len(rows)
    if len(rows)!=len(shifts):
        raise ValueError("expected one shift per gate")
    for (x, w, _, y, e), shift in zip(rows, shifts):
        x += Fraction(shift)
        mean = (integral(x+w/2)-integral(x-w/2))/w
        yield e-abs(gain*mean+offset-y)


def evaluate(*, gates_csv, settings, source, split, **options):
    """Report an exit only after an exact CSV witness and an outer comparison."""
    if "readings" in settings or "rounding" in options:
        raise ValueError("specify readings and their uncertainty in the CSV only")
    rows = parse(gates_csv)
    slope = Fraction(settings["gain"][1])*Fraction(settings["slew_W_s"])
    outer, inner = _budgets(rows, slope)
    result = assess(source=source, split=split, settings=dict(settings, readings=outer),
                    constant_fallback=True, affine_fallback=True, **options)
    result["input"] = dict(settings=settings, gates_csv=gates_csv, source=source, split=split, **options)
    result["outer_readings"] = outer
    if result["status"] in ("inconsistent", "missing_dependency"):
        return result
    gate = {k: settings[k] for k in ("gain", "offset_W", "slew_W_s", "rounds", "step_s")}

    def candidates():
        yield result["compatibility"]
        end = Fraction(gate["step_s"])*gate["rounds"]
        steady = constant_fit(rows, gate["gain"], gate["offset_W"], end)
        if steady is not None:
            yield steady
        line = affine_fit(rows, gate["gain"], gate["offset_W"], Fraction(gate["slew_W_s"]), end)
        if line is not None:
            yield line
        shifted = shifted_fit(rows, gate["gain"], gate["offset_W"], Fraction(gate["slew_W_s"]), end)
        if shifted is not None:
            yield shifted
        try:
            yield gate_fit(**gate, readings=inner, split=split)
        except ModuleNotFoundError as exc:
            if exc.name not in ("numpy", "scipy"):
                raise

    for fit in candidates():
        if fit["status"] == "witness":
            shifts = fit["jitter_s"] or [0]*len(rows)
            if len(rows)!=len(shifts):
                raise ValueError("expected one shift per gate")
            if any(abs(Fraction(d)) > row[2] for d, row in zip(shifts, rows)):
                continue
            slack = list(margins(rows, fit))
            if min(slack) >= 0:
                comparison = result["conditional"]
                return dict(result, compatibility=fit, gate_margin_W=list(map(str, slack)),
                            status=comparison["status"], limit_s=comparison["limit_s"])
    return dict(result, compatibility=dict(status="unresolved"),
                status="unresolved_compatibility", limit_s=None)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    try:
        report = example() if parser.parse_args().example else evaluate(**json.load(sys.stdin))
        print(json.dumps(report, allow_nan=False))
    except (KeyError, TypeError, ValueError, ArithmeticError, csv.Error, IndexError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
