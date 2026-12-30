"""Finite acquisition windows in a 17-second center span. #1110 comment 8235069305."""
from itertools import product
import json
import numpy as np
from jones_timed import setup, trial
from os_photonics.jones_probe import shutter_errors


def study(r, w, data, n, fixed):
    times = [*range(1, 17), *(17*j/n for j in range(n+1))]
    widths = [.1 if fixed else min(.5, .8*min(abs(t-u) for u in times if u != t))
              for t in times]
    meta = dict(segments=n, fixed=fixed, times_s=times, widths_s=widths)
    try:
        shutter_errors(times_s=times, widths_s=widths, errors=[0]*len(times), curvature=0)
    except ValueError as e:
        if str(e) != "overlapping exposures":
            raise
        yield dict(meta, radius_nm=r, wavelength_nm=w, status="overlap")
        return

    def capture(ideal, ratio, anchors, error):
        noise = error*np.sqrt(.1/np.asarray(widths))
        hard = shutter_errors(times_s=times, widths_s=widths, errors=noise, curvature=2*error)
        readings = []
        for i, (t, width) in enumerate(zip(times, widths)):
            signal = ideal[i] if i < 16 else ratio*ideal[0]
            drift = error*(32+4*t+t*t+width**2/12)
            sign = (-1)**(i+1) if i < 16 else (1 if i == 16 else (-1 if i == 16+n else (-1)**(i-17)))
            readings.append(signal+drift+.8*sign*noise[i])
        return (dict(squared_norm=2, readings=np.array(readings[:16]), errors=hard[:16]),
                list(zip(times[16:], readings[16:], hard[16:])))

    for scale, ratio in product((1, 10), (.25, .5, .875)):
        for result in trial(r, w, data, scale, ratio, "bounded", shared=True,
                            segments=n, shutter=capture):
            yield dict(result, **meta)


if __name__ == "__main__":
    for r, w in ((142.08, 532), (161, 488)):
        source = setup(r, w)
        for n, fixed in product((1, 2, 4, 8, 16), (True, False)):
            for row in study(r, w, source, n, fixed):
                print(json.dumps(row, allow_nan=False), flush=True)
