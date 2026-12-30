"""Check closed coverage and the latest certified exit across thickness slabs."""
from fractions import Fraction
import json

from flint import arb, ctx
from os_photonics.guided_optical_phase import _Slab, thickness_factor
from os_photonics.guided_trace_report import assess, example


def run():
    case = dict(example(), radius_ppm=5000, phase=True, thickness_ppm=5000)
    for parts in (0, True, 1.5):
        try:
            assess(**case, thickness_parts=parts)
        except ValueError:
            continue
        raise AssertionError(parts)

    result = assess(**case, thickness_parts=3)
    assert result["status"] == "exit"
    assert json.loads(json.dumps(result))["input"] == dict(case, thickness_parts=3)
    slabs = result["conditional"]["slabs"]
    assert [row["step"] for row in slabs] == [10, 9, 9]
    assert result["limit_s"] == slabs[0]["limit_s"]
    last = Fraction(-5000)
    with ctx.workprec(96):
        for row in slabs:
            a, b = map(Fraction, row["thickness_ppm"])
            assert last == a and b-a == Fraction(10000, 3)
            scale = thickness_factor(_Slab(a, b))
            for edge in (a, b):
                assert scale.contains(1+arb(edge.numerator)/(edge.denominator*10**6))
            last = b
    assert last == 5000

    for reading in case["settings"]["readings"]:
        reading[3] = .69
    mixed = assess(**case, thickness_parts=3)
    assert mixed["compatibility"]["status"] == "witness"
    assert [r["status"] for r in mixed["conditional"]["slabs"]] == ["unresolved", "exit", "exit"]
    assert mixed["status"] == "unresolved" and mixed["limit_s"] is None


if __name__ == "__main__":
    run()
