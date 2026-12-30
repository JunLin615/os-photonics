"""Finite-gate synthetic film check with exact parsed calibration constraints."""
from math import sin, cos, pi
import argparse
import json
from os_photonics.guided_trace_report import assess
from os_photonics.guided_ramp_arb import shutter


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layers", action="store_true", help="use five independent 5000 ppm factors")
    layers = parser.parse_args().layers
    for bits in (96, 160):
        for f in (.03, .035, .04, .045, .05, .055, .0375, .0425):
            freq = f*1000**.5/4e-4
            half = .5/freq
            for count in ((6, 12, 24) if bits == 96 else (6,)):
                spacing = half/count
                width = .8*spacing
                z = pi*freq*width
                gates = []
                for i in range(count):
                    center = (i+.5)*spacing
                    mean = .6-.36*cos(2*pi*freq*center)*sin(z)/z
                    gates.append([center, width, .1*spacing, mean, .001])
                for split in ((16,) if layers else (1, 16)):
                    settings = dict(bits=bits, segments=256, readings=gates, gain=[.995, 1.005],
                                    offset_W=[-.002, .002], slew_W_s=.36*2*pi*freq,
                                    rounds=24, step_s=half/24, subdivisions=split)
                    if layers:
                        result = assess(source="Synthetic", split=1, radius_ppm=5000, settings=settings)
                    else:
                        result = shutter(**settings)
                    print(json.dumps(dict(ratio=f, input=settings, result=result),
                                     allow_nan=False), flush=True)
