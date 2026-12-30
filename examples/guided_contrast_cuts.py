"""Replay the symmetric contrast and three asymmetric widths in both directions."""
import json
from os_photonics.guided_contrast_cuts import separate_csv
from os_photonics.guided_trace_csv import HEADER


if __name__ == "__main__":
    for sign in (-1, 1):
        for width in (250000000, 500000000, 375000000, 625000000):
            readings = (1000000, 1500000, 1000000) if width == 250000000 else (1500000, 1375000, 500000)
            for delta in (0, 1):
                data = [f"{sign*x},{w},0,{y+(delta if x==0 else 0)},0" for x, w, y in zip(
                    (-10**9, 0, 10**9), (250000000, 2000000000, width), readings)]
                case = dict(gates_csv=HEADER+"\n"+"\n".join(data), gain=[1., 1.],
                            offset_W=[0., 0.], slew_W_s=1)
                print(json.dumps(dict(case=case, result=separate_csv(**case))))
