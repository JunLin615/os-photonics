"""Explicit completions at the loose slope limit. #7 8235546145."""
import json
import numpy as np
from spectral_exclusion import study
from os_photonics.port_completion import check, radial


def candidates(row):
    args = row["args"]
    dx, dy = args["modes"][0]
    for t in np.linspace(-1., 1., 101):
        x, y = args["incident"]+t*dx, args["outgoing"]+t*dy
        for r in (0., .99):
            yield t, r, radial(incident=x, outgoing=y, input_radius=args["input_radius"],
                               output_radius=args["output_radius"], fraction=r)
    x, y = row["x"], row["y"]
    s = np.exp(.4j*row["offsets"])[:, None, None]*row["matrix"]
    if row["reverse"]:
        u = x[:, -1]/np.linalg.norm(x[:, -1])
        s[-1] -= 2*np.outer(s[-1]@u, u.conj())
    yield .8, "reflection", dict(incident=x, outgoing=y, matrices=s)


def solve(row):
    args = row["args"]
    dx, dy = args["modes"][0]
    for t, method, case in candidates(row):
        result = check(**case, frequency_Hz=args["frequency_Hz"], slope_per_Hz=args["slope_per_Hz"],
                       tolerance=1e-10)
        if result["status"] == "witness":
            assert row["local_status"] != "excluded"
            for key, delta, radius in (("incident", dx, "input_radius"),
                                       ("outgoing", dy, "output_radius")):
                assert np.all(np.linalg.norm(case[key]-args[key]-t*delta, axis=0) <= args[radius])
            return dict(coefficient=t, method=method, **{k: v.tolist() if k != "status" else v
                                                        for k, v in result.items()})
    return dict(status="unresolved")


if __name__ == "__main__":
    for row in study(True, True):
        if row["slope_per_THz"] == 4 and row["local_status"] != "excluded":
            print(json.dumps(dict(n=row["n"], i=row["i"], reverse=row["reverse"],
                                  **solve(row)), allow_nan=False))
