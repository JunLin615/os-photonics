"""Fixed sphere pair comparison with uniform angular and signed force checks."""
import json
import sys
from itertools import zip_longest
from flint import arb, ctx
from .radial_enclosure import enclose, _angular_series, _real


def compare(*, source, models, light, limits):
    """Single wavelength, vacuum, common lab spin +1. Use decimal strings or integers."""
    if (not isinstance(source, str) or not source.strip() or len(models) != 2
            or any(set(q) != {"core", "edge"} for q in models)
            or set(light) != {"radius_nm", "wavelength_nm", "irradiance_W_m2", "counter",
                                "order", "steps", "degree", "bits"}
            or type(light["bits"]) is not int or not 96 <= light["bits"] <= 512
            or set(limits) != {"force_floor_N", "torque_Nm", "power_W", "amplitude"}):
        raise ValueError("expected two half-core models, one drive, provenance and limits")
    with ctx.workprec(light["bits"]):
        budget = {k: _real(v) for k, v in limits.items()}
        if not all(v >= 0 for v in budget.values()):
            raise ValueError("negative budget")
        a, b = [enclose(**q, **light) for q in models]
        series = [_angular_series(m["driven"]) for m in (a, b)]
        tail = a["amplitude_tail"]+b["amplitude_tail"]
        bounds = [sum(abs(z-w) for z, w in zip_longest(x, y, fillvalue=0))+tail
                  for x, y in zip(*series)]
        left, right = a["force_N"], b["force_N"]
        torque = abs(a["spin_torque_Nm"]-b["spin_torque_Nm"])
        power = torque*(2*arb.pi()*299792458*10**9/_real(light["wavelength_nm"]))
        floor = budget["force_floor_N"]
        opposite = (left > floor and right < -floor) or (right > floor and left < -floor)
        same = (left > floor and right > floor) or (right < -floor and left < -floor)
        status = "opposite" if opposite else "same" if same else "unresolved"
        matched = (power <= budget["power_W"] and torque <= budget["torque_Nm"]
                   and all(x <= budget["amplitude"] for x in bounds))
        return dict(source=source, force_N=[str(left), str(right)], status=status,
                    torque_gap_Nm=str(torque), power_gap_W=str(power),
                    angular_upper=[str(x.upper()) for x in bounds],
                    matched=bool(matched), witness=bool(matched and opposite))


if __name__ == "__main__":
    json.dump([compare(**row) for row in json.load(sys.stdin)], sys.stdout, allow_nan=False)
