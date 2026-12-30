"""Compare physical thickness partitions and thermal time grids on 13AC gates."""
import argparse
import json
from math import cos, pi, sin

from os_photonics.guided_trace_report import assess


def six_gates(bits, steps, extra):
    """Regenerate guided_shutter's .04 F0 row without running other frequencies."""
    freq = .04*1000**.5/4e-4
    half = .5/freq
    spacing = half/6
    width = .8*spacing
    z = pi*freq*width
    gates = []
    for i in range(6):
        center = (i+.5)*spacing
        mean = .6-.36*cos(2*pi*freq*center)*sin(z)/z
        gates.append([center, width, .1*spacing, mean, .001])
    settings = dict(bits=bits, segments=256, readings=gates, gain=[.995, 1.005],
                    offset_W=[-.002, .002], slew_W_s=.36*2*pi*freq,
                    rounds=steps, step_s=half/steps, subdivisions=384//steps, signed="ordered")
    rounding = dict(center_ns=extra, width_ns=extra, reading_uW=extra, shift="center")
    return dict(source="Synthetic", settings=settings, split=1, radius_ppm=5000,
                rounding=rounding, phase=True, index_micro=[100, 100])


def sweep():
    for bits in (96, 160):
        for ppm in (0, 1000, 5000, 2500):
            for steps in (24, 48):
                for extra in (0, 1000):
                    case = six_gates(bits, steps, extra)
                    for parts in ((1, 4) if ppm else (1,)):
                        result = assess(**case, thickness_ppm=ppm, thickness_parts=parts)
                        print(json.dumps(result, allow_nan=False), flush=True)


def refine():
    for bits in (96, 160):
        case = six_gates(bits, 48, 1000)
        for parts in (4, 8, 16):
            result = assess(**case, thickness_ppm=5000, thickness_parts=parts)
            print(json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true", help="repeat and refine the wide rounded case")
    if parser.parse_args().refine:
        refine()
    else:
        sweep()
