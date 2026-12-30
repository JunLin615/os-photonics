"""Fixed detector offset or linear drift. #7 8233275802."""
from itertools import product
import json
import numpy as np
from os_photonics import session
from probe_segment import compare


if __name__ == "__main__":
    waves = np.array([400, 460, 510, 565, 720, 810, 900])
    offsets = [np.full(7, .05), .12*(waves-600)/300]
    with session() as run:
        for p in product((3, 4), (2, 3), ((-.6, .8), (-.85, .65)), offsets):
            print(json.dumps(compare(run, *p), allow_nan=False))
