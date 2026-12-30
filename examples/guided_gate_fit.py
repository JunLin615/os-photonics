"""Find compatible waveforms without using the generating sine during fitting."""
import json
from math import sin, cos, pi
from os_photonics.guided_gate_fit import gate_fit


if __name__ == "__main__":
    for ratio in (.005, .01, .02, .03, .015, .025, .035, .04):
        frequency = ratio*1000**.5/4e-4
        half = .5/frequency
        for count in (6, 12, 24):
            spacing = half/count
            width = .8*spacing
            z = pi*frequency*width
            gates = []
            for i in range(count):
                center = (i+.5)*spacing
                mean = .6-.36*cos(2*pi*frequency*center)*sin(z)/z
                gates.append([center, width, .1*spacing, mean, .001])
            data = dict(rounds=24, step_s=half/24, slew_W_s=.36*2*pi*frequency, readings=gates,
                        gain=[.995, 1.005], offset_W=[-.002, .002])
            for split in (1, 4):
                result = gate_fit(**data, split=split)
                print(json.dumps(dict(ratio=ratio, count=count, split=split, result=result)), flush=True)
