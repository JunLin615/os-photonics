"""Unmonitored incident component in the spectral study. #7 8237006640."""
import json
from os_photonics.port_exclusion import exclude
from spectral_exclusion import study as original


def study():
    for row in original(include_case=True):
        if not row["slope_per_THz"]:
            continue
        args = row["args"]
        args["local_pairs"] = True
        dx, dy = args["modes"][0]
        # Use a padded coordinate for the unseen channel. Neither its
        # complex measurement nor its calibration shift is supplied.
        dx, measured = dx.copy(), args["incident"].copy()
        dx[-1] = measured[-1] = 0.
        args.update(modes=[(dx, dy)], incident=measured)
        zero = exclude(**args)
        for factor in (1., 1.25):
            upper = factor*abs(row["x"][-1])
            triangle = exclude(**dict(args, input_radius=args["input_radius"]+upper))
            hidden = exclude(**args, hidden_input=upper)
            if not row["reverse"]:
                assert hidden["status"] != "excluded" and triangle["status"] != "excluded"
            yield dict(n=row["n"], i=row["i"], reverse=row["reverse"], factor=factor,
                       slope=row["slope_per_THz"], zero=zero["status"],
                       triangle=triangle["status"], orthogonal=hidden["status"])


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
