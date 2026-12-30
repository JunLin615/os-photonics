"""New oblique orientation and size parameter. #1110 comment 8235783740."""
import json
from jones_gradient import train, session
from jones_odd_side import trial

AXES = [([1, 2, 5], [2, -1, 0]), ([3, -4, 1], [1, 1, 1])]


if __name__ == "__main__":
    with session() as worker:
        direct = list(train(worker, 178, 473, .75, axes=AXES))
        for row in direct:
            print(json.dumps(row, allow_nan=False), flush=True)
        for row in trial(worker, 178, 473, direct, axes=AXES):
            print(json.dumps(row, allow_nan=False), flush=True)
