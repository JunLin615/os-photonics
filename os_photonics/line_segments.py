"""Average two-model force bounds over time-tagged phase acquisitions."""
import json
import sys
from flint import arb, ctx
from .line_force import prepare, replay as gate
from .radial_enclosure import _real


def replay(*, basis, source, kind, power, phases, weights, alpha, floor_N,
           constant_power_ratio, matched_force_weights, bits=224, unit_projection=False):
    """One power monitor and common positive relative weights across lines."""
    if (not phases or len(weights) != len(phases) or constant_power_ratio is not True
            or matched_force_weights is not True or type(alpha) not in (float, int)
            or not len(phases)*1e-12 <= alpha < 1 or type(bits) is not int or not 96 <= bits <= 512):
        raise ValueError("require a calibrated common power ratio, gate weights and adequate risk")
    with ctx.workprec(bits):
        w = list(map(_real, weights))
        if not all(x > 0 for x in w):
            raise ValueError("require positive relative weights")
        total = sum(w)
        floor = _real(floor_N)
        results = [gate(basis=basis, source=source, kind=kind, power=power, phase=phase,
                        alpha=alpha/len(phases), floor_N=floor_N, bits=bits,
                        unit_projection=unit_projection) for phase in phases]
        report = dict(source=source, kind=kind, alpha=alpha, gates=results)
        if any(r["status"] == "incompatible" for r in results):
            return dict(report, status="incompatible")
        if any("force_N" not in r for r in results):
            return dict(report, status="unresolved")

        def combine(field):
            return [sum(x*arb(y) for x, y in zip(w, row))/total
                    for row in zip(*(r[field] for r in results))]

        force = combine("force_N")
        signs = [1 if v > floor else -1 if v < -floor else 0 for v in force]
        status = "unresolved" if 0 in signs else "same" if signs[0] == signs[1] else "opposite"
        return dict(report, status=status, signs=signs, force_N=[v.str(more=True) for v in force],
                    imaginary=[v.str(more=True) for v in combine("imaginary")])


def solve(*, setup, frame):
    return replay(basis=prepare(**setup), bits=setup.get("bits", 224), **frame)


if __name__ == "__main__":
    json.dump(solve(**json.load(sys.stdin)), sys.stdout, allow_nan=False)
