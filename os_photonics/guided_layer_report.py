"""Compare common and independent thermal errors for one synthetic 532 nm film."""
import argparse
import json
import sys

from .guided_layer_band import layer_band
from .guided_scale_band import partition, scaled_band
from .guided_scale_chord import chord_band


def example():
    """Phase speed ceiling as a decimal fraction of F0."""
    return dict(max_ratio=".08", radius_ppm=5000, drift_mW=5,
                bits=96, segments=256, steps=96, pieces=4, preheat=4)


def assess(*, bits, pieces, preheat, max_ratio, radius_ppm, drift_mW, segments, steps):
    """Keep the two thermal uncertainty sets and all method outcomes separate."""
    if type(bits) is not int or bits < 64:
        raise ValueError("supply Arb precision of at least 64 bits")
    if any(type(n) is not int or n < 1 for n in (preheat, pieces)):
        raise ValueError("positive integer subdivision counts required")
    case = dict(max_ratio=max_ratio, radius_ppm=radius_ppm, drift_mW=drift_mW,
                segments=segments, steps=steps)
    report = dict(input=dict(case, bits=bits, pieces=pieces, preheat=preheat),
                  model="synthetic vacuum normal incidence at 532 nm, 101 nm film, 300 K bath",
                  initial="film and support in [300,320] K at initial trough",
                  drive="0.6 W mean, 0.36 W cosine, bounded mean and both quadrature errors",
                  F0_Hz="sqrt(1000)/0.0004", phase="nondecreasing, may pause",
                  limit_s=None, physical_peak_K=None)
    try:
        from flint import ctx
    except ModuleNotFoundError as exc:
        if exc.name != "flint":
            raise
        return dict(report, status="missing_dependency", dependency="python-flint")

    def evaluate(function, **additional):
        try:
            return function(**case, **additional)
        except ArithmeticError as exc:
            return dict(status="unresolved", reason=str(exc), limit_cycles=None, limit_s=None)

    with ctx.workprec(bits):
        common = dict(factors="one conductivity/contact conductance and one capacity factor",
                      separate_bounds=evaluate(scaled_band, tied=False),
                      blocks=evaluate(partition, pieces=pieces), chord=evaluate(chord_band))
        layers = dict(factors="two conductivity, two capacity and one contact conductance factor",
                      single=evaluate(layer_band), subdivided=evaluate(layer_band, preheat=preheat))
    return dict(report, status="reported", common=common, independent=layers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--example", action="store_true")
    try:
        result = example() if parser.parse_args().example else assess(**json.load(sys.stdin))
        print(json.dumps(result, allow_nan=False))
    except (TypeError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
