"""Check inter-gate coverage with and without the trough readings."""
from math import sin, cos, pi
import json
from os_photonics.guided_gate_floor import gate_floor
from os_photonics.guided_thermal_report import example


if __name__ == "__main__":
    model = example("plateau")
    for key in ("source", "method", "floor_W", "step_s"):
        del model[key]
    for f in (.03, .035, .04, .045, .05, .055):
        freq = f*1000**.5/4e-4
        half = .5/freq
        truth = [.6-.36*cos(pi*i/24) for i in range(24)]
        for count in (6, 12, 24):
            interval = half/count
            z = .8*pi*freq*interval
            readings = []
            for i in range(count):
                t = (i+.5)*interval
                y = .6-.36*cos(2*pi*freq*t)*sin(z)/z
                readings.append([t, .8*interval, .1*interval, y, .001])
            for removed in (0, count//6, count//3):
                last = [0.]*24
                for split in (1, 4, 16):
                    row = gate_floor(**model, readings=readings[removed:], gain=[.995, 1.005],
                                     offset_W=[-.002, .002], step_s=half/24,
                                     slew_W_s=.36*2*pi*freq, subdivisions=split)
                    floors = row["lower_W"]
                    assert all(a <= b <= c for a, b, c in zip(last, floors, truth))
                    last = floors
                    print(json.dumps(dict(ratio=f, count=count, removed=removed,
                                          split=split, result=row), allow_nan=False), flush=True)
