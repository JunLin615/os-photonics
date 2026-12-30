"""Shared settings with exposure drift. #7 comment 8230584970."""
from decimal import Decimal, localcontext
import json
from pathlib import Path

from flint import arb, ctx
from os_photonics.radial_enclosure import enclose
from os_photonics.slit_geometry import replay, _pair, _gain
from os_photonics.slit_edge_range import envelope, pixel


def classify(bound, pad):
    cap = arb(".0000999")
    status = "robust" if bound+pad <= cap else "counterexample" if bound > cap else "unresolved"
    return dict(corner_max=str(bound), upper=str((bound+pad).upper()), status=status)


def evaluate(label, gain, y, receiver):
    nominal = abs(receiver("0")[0][0]-gain*y)
    for rho in ("0", "1e-10", "1e-8", "1e-6", "1e-5"):
        radius = arb(rho)
        assert abs(gain-1)+radius <= arb(".001")
        shift = str(100*Decimal(rho))
        points, pad = receiver(shift)
        largest = arb(0)
        for z in points:
            largest = largest.max(abs(z-gain*y))
        # A disk times y is a disk. Its farthest point is attainable
        # for this field, even if gain is shared within an exposure.
        extra = radius*abs(y)
        yield dict(field=label, rho=rho, shift_deg=shift,
                   gain=classify(nominal+extra, 0), angle=classify(largest, pad),
                   joint=classify(largest+extra, pad))


def run(case):
    report = replay(**case)
    if report["status"] != "within":
        raise ValueError("expected a passing nominal record")
    visible, annular = map(_gain, (case["visible_gain"], case["annular_gain"]))
    shift = Decimal(case["center_shift_deg"])
    half = Decimal(".5")+Decimal(case["half_change_deg"])
    assert abs(shift)+Decimal(".001") <= Decimal(".01")
    assert case["annuli_deg"] == [[4, 10]]*2
    for i, item in enumerate(case["exposures"]):
        model = enclose(radius_nm=case["radius_nm"], wavelength_nm=532, core=case["index"],
                        edge=case["index"], counter=tuple(map(str, item["counter"])),
                        irradiance_W_m2=1000, order=10, steps=20, degree=64, bits=224)
        for k, reading in enumerate(item["scan"]["readings"]):
            center = Decimal(str(reading["angle_deg"]))+shift
            for j, key in enumerate(("S1", "S2")):
                bins = [tuple(map(str, z)) for z in case["weights"][k][j]]

                def detector(delta):
                    return pixel(model, channel=key, center_deg=str(center), half_deg=str(half),
                                 center_error_deg=delta, half_error_deg=0,
                                 weights=bins, slope=(0, ".35"))

                yield from evaluate(f"visible.{i}.{k}.{key}", visible,
                                    _pair(item["visible"][k][j]), detector)
        for j, key in enumerate(("forward", "backward")):
            def ring(delta):
                return envelope(model, limits_deg=(4, 10), errors_deg=(delta, delta),
                                sign=(-1)**j, linear=("-.35", "-.12") if j else (".35", ".12"),
                                quadratic=(0, ".11"))

            yield from evaluate(f"annular.{i}.{key}", annular, _pair(item["annular"][j]), ring)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1]/"examples/slit_geometry.json"
    with ctx.workprec(224), localcontext() as context:
        context.prec = 100
        for row in run(json.loads(path.read_text())):
            print(json.dumps(row, allow_nan=False))
