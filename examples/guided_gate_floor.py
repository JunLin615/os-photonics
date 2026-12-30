"""Synthetic shutter means under bounded jitter and common calibration."""
import json
from math import cos, pi, sin
from os_photonics.guided_gate_floor import gate_floor
from os_photonics.guided_thermal_report import example


if __name__ == "__main__":
    data = example("plateau")
    for k in ("source", "method", "floor_W", "step_s"):
        del data[k]
    for ratio in (.005, .01, .02, .03, .015, .025):
        frequency = ratio*1000**.5/4e-4
        half = .5/frequency
        for count in (6, 12, 24):
            spacing = half/count
            width = .8*spacing
            z = pi*frequency*width
            gates = []
            naive = []
            for i in range(count):
                center = (i+.5)*spacing
                mean = .6-.36*cos(2*pi*frequency*center)*sin(z)/z
                gates.append([center, width, .1*spacing, mean, .001])
                naive.extend([mean]*(24//count))
            result = gate_floor(**data, step_s=half/24, slew_W_s=.36*2*pi*frequency, readings=gates,
                                gain=[.995, 1.005], offset_W=[-.002, .002])
            exact = [.6-.36*cos(pi*i/24) for i in range(24)]
            assert all(a <= b for a, b in zip(result["lower_W"], exact))
            print(json.dumps(dict(ratio=ratio, count=count, result=result,
                                  invalid_naive=sum(a > b for a, b in zip(naive, exact))),
                             allow_nan=False), flush=True)
