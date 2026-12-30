"""Low multipole defect controls. #1110 comment 8229748289."""
import json
from os_photonics import session
from first_defect import trial


def cases():
    for axis, transverse in [([1, 2, 3], [2, -1, 0]), ([3, -1, 4], [1, 3, 0])]:
        for n in (6, 8):
            for wave in (532, 488):
                yield axis, transverse, n, wave, 2
    for axis, transverse in [([1, 3, -2], [3, -1, 0]), ([-2, 1, 4], [1, 2, 0])]:
        yield axis, transverse, 7, 515, 2
    for winding in (2, -2):
        yield [2, -3, 1], [3, 2, 0], 6, 561, winding


if __name__ == "__main__":
    with session() as worker:
        for case in cases():
            for control in (3, 4, 5):
                for row in trial(worker, *case, control):
                    print(json.dumps(row, allow_nan=False), flush=True)
