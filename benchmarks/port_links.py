"""A coherent split drive with bounded differential phase. #7 8237864318."""
import json
import numpy as np
from os_photonics.port_exclusion import exclude
from spectral_exclusion import study as original


def study():
    for row in original(include_case=True):
        slope = row["slope_per_THz"]
        if not slope:
            continue
        args = row["args"]
        dx, dy = args["modes"][0]
        dx, measured = dx.copy(), args["incident"].copy()
        dx[-1] = measured[-1] = 0.
        n = measured.shape[1]
        cap = 5.
        assert max(abs(row["x"][-1])) <= cap
        args.update(modes=[(dx, dy)], incident=measured, hidden_input=np.full(n, cap),
                    local_pairs=True)
        df = row["offsets"][-1]-row["offsets"][-2]
        for rate in (0., -.2, .2):
            # Only the hidden component changes. Keep output errors paired.
            change = row["x"][-1,-1]*np.expm1(1j*rate*df)
            delta = row["matrix"][:, -1]*change*np.exp(.4j)
            outgoing = args["outgoing"].copy()
            outgoing[:, -1] += -delta if row["reverse"] else delta
            trial = dict(args, outgoing=outgoing)
            prior = exclude(**trial)
            link = (n-2, n-1, 1j)
            exact = exclude(**trial, hidden_links=[(*link, 0.)])
            loose = exclude(**trial, hidden_links=[(*link, cap*.2*df)])
            if not row["reverse"]:
                assert prior["status"] == loose["status"] == "unresolved"
                if not rate:
                    assert exact["status"] == "unresolved"
            assert prior["witness"]["gap"] <= loose["witness"]["gap"] <= exact["witness"]["gap"]
            yield dict(n=row["n"], i=row["i"], slope=slope, reverse=row["reverse"],
                       rate=rate, independent=prior["status"], bounded=loose["status"],
                       fixed=exact["status"])


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
