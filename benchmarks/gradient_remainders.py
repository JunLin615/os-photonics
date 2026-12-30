"""Reuse the balls from gradient_derivative.py. #1110 comment 8232448217."""
import json
import sys
from flint import arb, ctx
from os_photonics.force_curvature import bound, derivative


def trial(row):
    cap = bound(radius_nm=row["radius_nm"], wavelength_nm=532, irradiance_W_m2=1000,
                mean_index=("1.5", ".01"), gradient_extent=".005", disk=".012", bits=256)
    h = arb(row["half_width"])
    if not abs(arb(row["center"]))+h < arb(".005"):
        raise ValueError("outside analytic domain")
    floor = arb("1e-28")
    for check in row["checks"]:
        nodes = check["nodes"]
        pairs = [list(map(arb, row["values"][t])) for t in nodes]
        if nodes[0] != "-1" or nodes[-1] != "1":
            raise ValueError("need endpoint data")
        consistent = all(a.overlaps(b) and abs(a-b) <= floor and
                         abs(a) > floor and abs(b) > floor for a, b in pairs)
        opposite = pairs[0][1]*pairs[-1][1] < 0
        for method in ("direct", "inverse", "shared"):
            result = derivative(nodes=list(map(arb, nodes)), values=[b for _, b in pairs],
                                half_width=h, disk=arb(".012"), analytic_force_N=cap["analytic_force_N"],
                                method=method)
            yield dict(radius_nm=row["radius_nm"], center=row["center"], half_width=row["half_width"],
                       degree=len(nodes)-1, method=method, report=result, consistent=consistent,
                       opposite=opposite, unique=consistent and opposite and result["monotone"])


if __name__ == "__main__":
    with ctx.workprec(256):
        for line in sys.stdin:
            for record in trial(json.loads(line)):
                print(json.dumps(record, default=str), flush=True)
