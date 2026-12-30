"""Analytic derivative enclosures for wider root intervals. #1110 comment 8232407176."""
from decimal import Decimal, localcontext
import json
import sys

from flint import arb, ctx
from os_photonics.force_curvature import bound, derivative
from os_photonics.radial_enclosure import enclose


def trial(row):
    radius = row["radius_nm"]
    root, = row["fine"]["candidates"]
    center = Decimal(str(root)).quantize(Decimal("1e-12"))
    cap = bound(radius_nm=radius, wavelength_nm=532, irradiance_W_m2=1000,
                mean_index=("1.5", ".01"), gradient_extent=".005", disk=".012", bits=256)
    h = ".001"

    def force(t, order, steps, degree, bits):
        d = center+Decimal(t)*Decimal(h)
        if abs(d) > Decimal(".005"):
            raise ValueError("outside analytic bound")
        core = Decimal("1.5")-17*d/32
        return enclose(radius_nm=radius, wavelength_nm=532, core=(str(core), ".01"),
                       edge=(str(core+d), ".01"), counter=(0, 1), irradiance_W_m2=1000,
                       order=order, steps=steps, degree=degree, bits=bits)["force_N"]

    nodes = ["-1", "-.94", "-.77", "-.5", "-.17", ".17", ".5", ".77", ".94", "1"]
    values = {t: [force(t, 10, 20, 64, 224), force(t, 12, 24, 72, 256)] for t in nodes}
    checks = []
    for indices in ([0, 3, 5, 6, 9], [0, 2, 3, 4, 5, 6, 7, 9], range(10)):
        chosen = [nodes[i] for i in indices]
        pairs = [values[t] for t in chosen]
        floor = arb("1e-28")
        consistent = all(a.overlaps(b) and abs(a-b) <= floor and
                         abs(a) > floor and abs(b) > floor for a, b in pairs)
        report = derivative(nodes=list(map(arb, chosen)), values=[b for _, b in pairs],
                            half_width=arb(h), disk=arb(".012"), analytic_force_N=cap["analytic_force_N"])
        opposite = pairs[0][1]*pairs[-1][1] < 0
        checks.append(dict(nodes=chosen, consistent=consistent, opposite=opposite, report=report,
                           unique=consistent and opposite and report["monotone"]))
    return dict(radius_nm=radius, center=str(center), half_width=h, values=values,
                bounds=cap, checks=checks)


if __name__ == "__main__":
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        for line in sys.stdin:
            row = json.loads(line)
            if row["nodes"] == 9:
                print(json.dumps(trial(row), default=str), flush=True)
