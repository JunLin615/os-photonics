"""Chebyshev amplitude and flux checks. #1110 comment 8231959148."""
import json
from radial_forecast import cases, trial


def inputs():
    yield from cases()
    for spin, counter in ((1, [0, 1]), (-1, [.4, -.7])):
        yield dict(next(cases()), radius_nm=154, wavelength_nm=459,
                   mean_index=[1.68, .003], counter=counter, spin=spin,
                   gradients=[-.023, .023, -.067, .067, -.097, .097])


if __name__ == "__main__":
    for query in inputs():
        for count in (3, 5, 9):
            for row in trial(dict(query, nodes=count)):
                print(json.dumps(row, allow_nan=False), flush=True)
