"""Regroup identical shutter subintervals into shorter thermal steps."""
import argparse
from fractions import Fraction
import json
import sys

from .guided_trace_report import assess, example as trace_example


def example():
    """A synthetic trace with eight power subdivisions per time step."""
    case = trace_example()
    case["settings"]["subdivisions"] = 8
    return dict(case=case, factor=2)


def refine(*, case, factor):
    """Compare two thermal step lengths with an identical power partition."""
    if type(factor) is not int or factor < 2:
        raise ValueError("integer refinement factor of at least two required")
    settings = case["settings"]
    sub = settings.get("subdivisions", 1)
    if type(sub) is not int or sub < 1 or sub % factor:
        raise ValueError("factor must divide the power subdivision count")
    exact = Fraction(settings["step_s"])/factor
    step = float(exact)
    if not step > 0 or step != exact:
        raise ValueError("refinement would change the time axis")
    fine = dict(settings, step_s=step, rounds=settings["rounds"]*factor, subdivisions=sub//factor)
    coarse = assess(**case)
    if coarse["status"] in ("missing_dependency", "inconsistent"):
        return dict(coarse=coarse, fine=None, same_partition=None)
    refined = assess(**dict(case, settings=fine))
    if coarse["compatibility"] != refined["compatibility"]:
        raise ArithmeticError("same gates and time span gave different compatibility results")
    low = refined["conditional"]["lower_W"]
    grouped = [min(low[i:i+factor]) for i in range(0, len(low), factor)]
    if grouped != coarse["conditional"]["lower_W"]:
        raise ArithmeticError("regrouping changed the power partition")
    return dict(coarse=coarse, fine=refined, same_partition=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    try:
        row = example() if parser.parse_args().example else refine(**json.load(sys.stdin))
        print(json.dumps(row, allow_nan=False))
    except (KeyError, TypeError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
